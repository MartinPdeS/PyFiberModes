#pragma once
#include "assignment.h"
#include "engine.h"
#include <numeric>

namespace modes {
using Matrix=std::vector<Complex>;

// Small dense, complex one-sided Jacobi SVD. Work with A directly so
// nearly dependent columns do not lose another factor of condition number.
// Columns of left contain U after normalization, and right contains V.
struct Decomposition {
    std::size_t n;
    Matrix left,right;
    std::vector<double> sigma;
    Decomposition(Matrix values,std::size_t size):
        n(size),left(std::move(values)),right(n*n),sigma(n) {
        if (n && (n>left.size()/n || n*n!=left.size())) throw std::invalid_argument("expected square matrix");
        for (auto v:left) if (!std::isfinite(std::abs(v))) throw std::invalid_argument("nonfinite matrix");
        for (std::size_t i=0;i<n;++i) right[i*n+i]=1;
        constexpr double eps=std::numeric_limits<double>::epsilon();
        for (int sweep=0;sweep<80;++sweep) {
            bool done=true;
            for (std::size_t i=0;i<n;++i) for (std::size_t j=i+1;j<n;++j) {
                double a=0,b=0;
                Complex dot{};
                for (std::size_t k=0;k<n;++k) {
                    const auto p=left[k*n+i], q=left[k*n+j];
                    a+=std::norm(p); b+=std::norm(q);
                    dot+=std::conj(p)*q;
                }
                const double r=std::abs(dot);
                if (r<=8*eps*std::sqrt(a)*std::sqrt(b) || !a || !b) continue;
                const double z=(b-a)/(2*r);
                const double t=std::copysign(1.,z)/(std::abs(z)+std::hypot(1.,z));
                const double c=1/std::hypot(1.,t),s=c*t;
                const auto phase=std::conj(dot)/r;
                for (auto *m:{&left,&right}) for (std::size_t k=0;k<n;++k) {
                    const auto p=(*m)[k*n+i],q=phase*(*m)[k*n+j];
                    (*m)[k*n+i]=c*p-s*q;
                    (*m)[k*n+j]=s*p+c*q;
                }
                done=false;
            }
            if (done) break;
            if (sweep==79) throw std::runtime_error("modal decomposition did not converge");
        }
        double maximum=0;
        for (std::size_t j=0;j<n;++j) {
            for (std::size_t i=0;i<n;++i) sigma[j]+=std::norm(left[i*n+j]);
            maximum=std::max(maximum,sigma[j]=std::sqrt(sigma[j]));
        }
        for (std::size_t j=0;j<n;++j) {
            if (sigma[j]<=n*eps*maximum) sigma[j]=0;
            else for (std::size_t i=0;i<n;++i) left[i*n+j]/=sigma[j];
        }
    }

    Matrix polar() {
        // Complete the null space deterministically for singular overlap blocks.
        for (std::size_t j=0;j<n;++j) if (!sigma[j]) {
            for (std::size_t axis=0;axis<n;++axis) {
                for (std::size_t k=0;k<n;++k) left[k*n+j]=k==axis;
                for (int pass=0;pass<2;++pass)
                    for (std::size_t i=0;i<n;++i) if (sigma[i] || i<j) {
                        Complex dot{};
                        for (std::size_t k=0;k<n;++k) dot+=std::conj(left[k*n+i])*left[k*n+j];
                        for (std::size_t k=0;k<n;++k) left[k*n+j]-=dot*left[k*n+i];
                    }
                double norm=0;
                for (std::size_t k=0;k<n;++k) norm+=std::norm(left[k*n+j]);
                if (norm>1e-12) {
                    for (std::size_t k=0;k<n;++k) left[k*n+j]/=std::sqrt(norm);
                    break;
                }
            }
        }
        Matrix result(n*n);
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j)
            for (std::size_t k=0;k<n;++k) result[i*n+j]+=left[i*n+k]*std::conj(right[j*n+k]);
        return result;
    }

    Matrix least_squares(const Matrix &rhs) const {
        Matrix solution(n);
        for (std::size_t j=0;j<n;++j) if (sigma[j]) {
            Complex dot{};
            for (std::size_t i=0;i<n;++i) dot+=std::conj(left[i*n+j])*rhs[i];
            for (std::size_t i=0;i<n;++i) solution[i]+=right[i*n+j]*(dot/sigma[j]);
        }
        return solution;
    }
};

inline Matrix project(const FieldGrid &target,const std::vector<GridPtr> &basis) {
    const auto n=basis.size();
    if (n && n>Matrix().max_size()/n) throw std::length_error("basis too large");
    Matrix gram(n*n), rhs(n);
    for (std::size_t i=0;i<n;++i) {
        if (!basis[i]) throw std::invalid_argument("null field");
        rhs[i]=overlap(*basis[i],target,true);
        for (std::size_t j=0;j<=i;++j) {
            gram[i*n+j]=overlap(*basis[i],*basis[j],true);
            gram[j*n+i]=std::conj(gram[i*n+j]);
        }
    }
    return Decomposition(std::move(gram),n).least_squares(rhs);
}

struct Alignment {
    std::vector<std::size_t> order;
    Matrix aligned;
    std::vector<double> confidence,phase;
    Alignment(std::span<const Complex> previous,std::span<const Complex> current,
              std::span<const double> indices,double tolerance) {
        const auto n=indices.size();
        if (!n || !current.size() || current.size()%n || previous.size()!=current.size() ||
            n>Matrix().max_size()/n || !(tolerance>=0 && std::isfinite(tolerance)))
            throw std::invalid_argument("inconsistent tracking inputs");
        const auto width=current.size()/n;
        order.resize(n); aligned.resize(current.size());
        confidence.assign(n,missing); phase.assign(n,missing);
        Matrix products(n*n);
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j)
            products[i*n+j]=product(previous.subspan(i*width,width),current.subspan(j*width,width),{});
        assign_modes(products,order);
        std::vector<bool> used(n);
        for (std::size_t i=0;i<n;++i)
            std::copy_n(current.data()+order[i]*width,width,aligned.data()+i*width);
        for (std::size_t i=0;i<n;++i) {
            if (used[i] || !std::isfinite(indices[order[i]])) continue;
            std::vector<std::size_t> group;
            bool valid=true;
            for (std::size_t j=i;j<n;++j) if (!used[j] &&
                std::abs(indices[order[j]]-indices[order[i]])<=tolerance) {
                used[j]=true;
                group.push_back(j);
                const auto row=previous.subspan(j*width,width);
                if (!product(row,row,{}).real()) valid=false;
            }
            if (!valid) continue;
            const auto m=group.size();
            Matrix block;
            for (auto a:group) for (auto b:group) block.push_back(products[a*n+order[b]]);
            if (m==1) phase[i]=-std::arg(block[0]);
            const auto rotation=Decomposition(std::move(block),m).polar();
            for (std::size_t a=0;a<m;++a) {
                const auto branch=group[a];
                auto row=std::span<Complex>(aligned).subspan(branch*width,width);
                std::fill(row.begin(),row.end(),Complex{});
                for (std::size_t b=0;b<m;++b) {
                    const auto source=current.subspan(order[group[b]]*width,width);
                    const auto factor=std::conj(rotation[a*m+b]);
                    for (std::size_t k=0;k<width;++k) row[k]+=factor*source[k];
                }
                confidence[branch]=std::abs(product<Complex>(previous.subspan(branch*width,width),row,{}));
            }
        }
    }
};

// Each trajectory owns only two field bases. Disjoint lines can be
// processed concurrently after the root grid has been evaluated.
struct Tracking {
    std::string method;
    bool radial,area,cutoffs;
    std::size_t side;
    double limit,tolerance;

    void run(const Grid &grid,std::vector<Spectrum> &values,int workers) const {
        const auto n=grid.modes.size(), waves=grid.wavelengths.size();
        const auto lines=radial ? waves : grid.scales.size();
        const auto steps=radial ? grid.scales.size() : waves;
        const bool align=method=="overlap";
        if (!align && method!="index" && method!="label") throw std::invalid_argument("invalid tracking");
        if ((align || area) && (side<2 || side>Matrix().max_size()/3/n/side ||
            !(limit>=0 && std::isfinite(limit)))) throw std::invalid_argument("invalid tracking grid");
        const auto stride=grid.spectral ? offsets.size() : 1;
        const auto max_scale=*std::max_element(grid.scales.begin(),grid.scales.end());
        auto scan=[&](std::size_t line) {
            Matrix previous;
            std::vector<std::size_t> order(n);
            std::vector<double> indices(n);
            double bound=limit;
            for (std::size_t step=0;step<steps;++step) {
                const auto wave=radial ? line : step, scale=radial ? step : line;
                auto row=std::span<Spectrum>(values).subspan((scale*waves+wave)*n,n);
                Fiber sample=grid.fibers[grid.fibers.size()==1 ? 0 : wave*stride+stride/2];
                sample.k=tau/grid.wavelengths[wave];
                if (!bound) bound=4*sample.radii.front()*max_scale;
                for (auto &r:sample.radii) r*=grid.scales[scale];
                std::iota(order.begin(),order.end(),0);
                Matrix current(align ? 3*side*side*n : 0);
                for (std::size_t j=0;j<n;++j) {
                    auto &s=row[j];
                    s.assigned=j;
                    indices[j]=s.root.value;
                    if (!s.root.valid()) continue;
                    if (cutoffs) {
                        s.cutoff=modal_cutoff(sample,grid.modes[j],grid.settings.budget);
                        const auto high=*std::max_element(sample.indices.begin(),sample.indices.end());
                        s.cutoff_wave=tau*sample.radii.back()*std::sqrt(square(high)-square(sample.indices.back()))/s.cutoff;
                    }
                    if (!align && !area) continue;
                    FieldGrid field(Profile(sample,grid.modes[j],indices[j],bound,side),0,0,1);
                    s.area=field.effective_area();
                    if (align) {
                        if (!(field.norm>0 && std::isfinite(field.norm))) throw std::runtime_error("invalid field norm");
                        const double factor=1/std::sqrt(field.norm);
                        for (std::size_t k=0;k<3*field.count;++k)
                            current[j*3*field.count+k]=factor*field.data[k];
                    }
                }
                if (method=="index") {
                    std::stable_sort(order.begin(),order.end(),[&](auto a,auto b){
                        return std::isfinite(indices[a]) && (!std::isfinite(indices[b]) || indices[a]>indices[b]);
                    });
                } else if (align && step) {
                    Alignment match(previous,current,indices,tolerance);
                    order=std::move(match.order);
                    previous=std::move(match.aligned);
                    for (std::size_t j=0;j<n;++j) {
                        row[order[j]].overlap=match.confidence[j];
                        row[order[j]].phase_shift=match.phase[j];
                    }
                } else if (align) {
                    previous=std::move(current);
                    for (auto &s:row) s.phase_shift=0;
                }
                if (method!="label") {
                    const std::vector<Spectrum> copy(row.begin(),row.end());
                    for (std::size_t j=0;j<n;++j) row[j]=copy[order[j]];
                }
            }
        };
        std::atomic_size_t next{0};
        auto work=[&] {
            while (true) {
                const auto line=next.fetch_add(1,std::memory_order_relaxed);
                if (line>=lines) return;
                scan(line);
            }
        };
        const auto count=std::min<std::size_t>({lines,static_cast<unsigned>(workers),
                                               std::max(1u,std::thread::hardware_concurrency())});
        std::vector<std::future<void>> tasks;
        for (std::size_t i=1;i<count;++i) tasks.push_back(std::async(std::launch::async,work));
        work();
        for (auto &task:tasks) task.get();
    }
};
}
