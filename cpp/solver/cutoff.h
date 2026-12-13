#pragma once
#include "step.h"

namespace modes {
// At cutoff beta = n_exterior*k. Reduce both interfaces to dimensionless
// transverse arguments. In evanescent regions the basis is I,K instead of J,Y.
struct ThreeLayer {
    double a,b,c,ratio,contrast,scale;
    explicit ThreeLayer(const Fiber &f):
        a(square(f.indices[0])), b(square(f.indices[1])), c(square(f.indices[2])),
        ratio(f.radii[0]/f.radii[1]), contrast((c-b)/(c+b)), scale(std::max(a,b)-c) {}

    double equation(double v, Mode mode) const {
        const int n=mode.order;
        const double x=v*ratio*std::sqrt(std::abs(a-c)/scale);
        const double z=v*std::sqrt(std::abs(b-c)/scale), y=z*ratio;
        const auto core=a<c ? Kind::I : Kind::J;
        const auto reg=b<c ? Kind::I : Kind::J;
        const auto sing=b<c ? Kind::K : Kind::Y;
        auto A=[&](int i){return basis(core,i,x);};
        auto B=[&](int i){return basis(reg,i,y);};
        auto C=[&](int i){return basis(sing,i,y);};
        auto D=[&](int i){return basis(reg,i,z);};
        auto E=[&](int i){return basis(sing,i,z);};
        auto det=[&](int i,int j){return B(i)*E(j)-C(i)*D(j);};
        auto sum=[&](int i,int j){return B(i)*E(j)+C(i)*D(j);};
        if (mode.family==Family::LP) {
            if (a==c) return det(n+1,n-1);
            return x*A(n-1)*(b>c ? det(n,n-1) : sum(n,n-1))-y*A(n)*det(n-1,n-1);
        }
        if (mode.family==Family::TE)
            return A(0)*(b>c ? 1 : -1)*det(2,0)-(a<c ? -1 : 1)*A(2)*det(0,0);
        if (mode.family==Family::TM)
            return (a==c ? 2 : x*A(0))*b*(b>c ? det(1,0) : sum(1,0))
                 -(a==c ? 1 : A(1))*a*y*det(0,0);

        const bool eh=mode.family==Family::EH;
        if (a==c) return eh ? det(n+2,n)-contrast*det(n,n)
                            : -det(n,n-2)+contrast*det(n,n);
        const double sign=(a<c)==(b<c) ? 1 : -1;
        const double f=derivative(core,n,x)/(A(n)*x);
        const double k1=-sign*(a+b)*f/b;
        const double k2=a*f*f/b-square(n)*c/b*square(1/square(x)-sign/square(y));
        const double branch=eh ? sign : (a>b && b>c ? (n==1 ? -1 : 1) : -sign);
        const double delta=y*(n/square(y)+(k1+branch*std::sqrt(square(k1)-4*k2))/2);
        if (eh) return b<c ? sum(n+1,n)+delta*det(n,n) : det(n+1,n)-delta*det(n,n);
        const double g1=B(n)*delta+(b<c ? 1 : -1)*B(n+1), g2=C(n)*delta-C(n+1);
        return D(n-2)*g2-E(n-2)*g1+contrast*(b<c ? 1 : -1)*(D(n)*g2-E(n)*g1);
    }

    double solve(Mode mode,int budget) const {
        if (scale<=0) return missing;
        // Build predecessor bounds iteratively so large orders never recurse.
        double low=0;
        auto next=[&](Mode m) {
            if (!std::isfinite(low)) return;
            const bool higher=m.radial>1 || m.family==Family::EH;
            const double step=higher ? (low>4 ? .05/low : .1) : (m.order ? .05/low : .1);
            const double start=higher ? low+step/100 : (m.order ? low-step/100 : .1);
            if (!(step>0 && std::isfinite(step))) { low=missing; return; }
            low=scan([&](double v){return equation(v,m);},start,start+250,step,1e-15,budget,true).value;
        };
        if (mode.order || mode.family==Family::LP) next(Mode("TE",0,1));
        if (mode.family==Family::LP && !mode.order) next(Mode("LP",1,1));
        for (int i=1;i<=mode.radial && std::isfinite(low);++i) {
            if (mode.hybrid()) {
                if (i==1 && mode.order==1) low=0;
                else next(Mode("HE",mode.order,i));
                if (i<mode.radial || mode.family==Family::EH) next(Mode("EH",mode.order,i));
            } else if (i>1 || mode.order || mode.family!=Family::LP) {
                auto current=mode;
                current.radial=i;
                next(current);
            }
        }
        return low;
    }
};

inline double modal_cutoff(const Fiber &fiber, Mode mode, int budget) {
    mode.validate();
    if (mode.radial==1 && ((mode.family==Family::LP && !mode.order) ||
        (mode.family==Family::HE && mode.order==1))) return 0;
    if (fiber.indices.size()==2) return cutoff(fiber,mode,budget);
    if (fiber.indices.size()!=3) throw std::invalid_argument("cutoff requires two or three layers");
    if (fiber.indices[0]==fiber.indices[1] || fiber.indices[1]==fiber.indices[2]) {
        if (fiber.indices.front()<=fiber.indices.back()) return missing;
        const double radius=fiber.indices[1]==fiber.indices[2] ? fiber.radii[0] : fiber.radii[1];
        Fiber reduced({radius},{fiber.indices.front(),fiber.indices.back()},tau/fiber.k,fiber.admittance);
        return cutoff(reduced,mode,budget)*fiber.radii.back()/radius;
    }
    return ThreeLayer(fiber).solve(mode,budget);
}
}
