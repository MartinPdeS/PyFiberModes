#pragma once
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

// The optimizer owns its populations. All coordinates are fractions of the
// physical bounds so meter and dimensionless variables have comparable scales.
namespace design {
using Point = std::vector<double>;
constexpr double infinity = std::numeric_limits<double>::infinity();

struct Candidate {
    Point x;
    double loss = infinity;
    bool operator<(const Candidate &other) const { return loss < other.loss; }
};

struct Search {
    std::function<double(const Point &)> objective;
    int evaluations = 0;
    bool converged = false;

    Candidate evaluate(Point x) {
        ++evaluations;
        const double loss = objective(x);
        return {std::move(x), std::isfinite(loss) ? loss : infinity};
    }

    // One-dimensional bounded Brent minimization. Always evaluate both
    // endpoints because the best physically feasible design can be a bound.
    Candidate bounded(double tolerance, int iterations) {
        if (!(tolerance > 0) || iterations < 0) throw std::invalid_argument("invalid minimization settings");
        constexpr double golden = 0.38196601125010515;
        double a = 0, b = 1, step = 0, previous = 0;
        Candidate best = evaluate({a});
        best = std::min(best,evaluate({b}));
        Candidate x = evaluate({golden}), w = x, v = x;
        for (int i=0; i<iterations; ++i) {
            double mid = std::midpoint(a,b), current = x.x[0];
            const double margin = tolerance/3 + 4*std::numeric_limits<double>::epsilon();
            if (std::abs(current-mid) + (b-a)/2 <= 2*margin) {
                converged = std::isfinite(std::min(best,x).loss);
                break;
            }
            bool interpolate = false;
            if (std::abs(previous) > margin && std::isfinite(v.loss) && std::isfinite(w.loss)) {
                const double r = (current-w.x[0])*(x.loss-v.loss);
                const double q = (current-v.x[0])*(x.loss-w.loss);
                if (q != r) {
                    const double proposal = ((current-v.x[0])*q-(current-w.x[0])*r)/(2*(r-q));
                    if (std::abs(proposal) < std::abs(previous)/2 && current+proposal > a &&
                        current+proposal < b) {
                        previous = step;
                        step = std::min(current+proposal-a,b-current-proposal) < 2*margin
                             ? std::copysign(margin,mid-current) : proposal;
                        interpolate = true;
                    }
                }
            }
            if (!interpolate) {
                previous = (current < mid ? b : a)-current;
                step = golden*previous;
            }
            double trial = current + std::copysign(std::max(margin,std::abs(step)),step);
            auto u = evaluate({std::clamp(trial,a,b)});
            if (u.loss <= x.loss) {
                (trial < current ? b : a) = current;
                v = w; w = x; x = std::move(u);
            } else {
                (trial < current ? a : b) = trial;
                if (u.loss <= w.loss || w.x == x.x) { v = w; w = std::move(u); }
                else if (u.loss <= v.loss || v.x == x.x || v.x == w.x) v = std::move(u);
            }
        }
        return std::min(best,x);
    }

    Candidate simplex(Point start, const Point &tolerance, double ftol, int iterations) {
        const auto n = start.size();
        if (!n || tolerance.size()!=n || iterations < 0 || !(ftol >= 0))
            throw std::invalid_argument("invalid simplex settings");
        std::vector<Candidate> vertices{evaluate(start)};
        for (std::size_t j=0; j<n; ++j) {
            auto x = start;
            x[j] += x[j] > .5 ? -.05 : .05;
            vertices.push_back(evaluate(std::move(x)));
        }
        for (int iteration=0; iteration<iterations; ++iteration) {
            std::sort(vertices.begin(),vertices.end());
            auto &best = vertices.front(), &worst = vertices.back();
            bool small = std::isfinite(worst.loss) && worst.loss-best.loss <= ftol;
            Point center(n,0);
            for (std::size_t i=0; i<n; ++i) {
                for (std::size_t j=0; j<n; ++j) {
                    center[j] += vertices[i].x[j]/n;
                    small &= std::abs(vertices[i+1].x[j]-best.x[j]) <= tolerance[j];
                }
            }
            if (small) { converged = true; return best; }
            auto trial = [&](double scale) {
                Point x(n);
                for (std::size_t j=0; j<n; ++j)
                    x[j] = std::clamp(center[j]+scale*(center[j]-worst.x[j]),0.,1.);
                return evaluate(std::move(x));
            };
            auto reflected = trial(1);
            if (reflected < best) {
                worst = std::min(reflected,trial(2));
            } else if (reflected < vertices[n-1]) {
                worst = std::move(reflected);
            } else {
                auto contraction = trial(reflected < worst ? .5 : -.5);
                if (contraction < std::min(worst,reflected)) worst = std::move(contraction);
                else {
                    for (std::size_t i=1; i<=n; ++i) {
                        auto x = vertices[i].x;
                        for (std::size_t j=0; j<n; ++j) x[j] = std::midpoint(x[j],best.x[j]);
                        vertices[i] = evaluate(std::move(x));
                    }
                }
            }
        }
        return *std::min_element(vertices.begin(),vertices.end());
    }

    Candidate evolution(std::size_t n, int multiplier, int iterations, unsigned seed,
                        double relative, double absolute, double crossover, double low, double high,
                        bool polish) {
        if (!n || multiplier < 1 || iterations < 0 || !(relative >= 0 && absolute >= 0) ||
            !(crossover >= 0 && crossover <= 1 && low >= 0 && low <= high && high < 2) ||
            n > std::vector<Candidate>().max_size()/multiplier)
            throw std::invalid_argument("invalid differential evolution settings");
        std::mt19937 generator(seed);
        std::uniform_real_distribution<double> uniform;
        const auto count = std::max<std::size_t>(5,n*multiplier);
        std::uniform_int_distribution<std::size_t> draw(0,count-1), axis(0,n-1);
        std::vector<Candidate> population(count,Candidate{Point(n)});
        // Latin hypercube initialization stratifies each independent axis.
        std::vector<std::size_t> bins(count);
        std::iota(bins.begin(),bins.end(),0);
        for (std::size_t j=0;j<n;++j) {
            std::shuffle(bins.begin(),bins.end(),generator);
            for (std::size_t i=0;i<count;++i)
                population[i].x[j] = (bins[i]+uniform(generator))/count;
        }
        for (auto &candidate : population) candidate = evaluate(std::move(candidate.x));
        auto best = *std::min_element(population.begin(),population.end());
        for (int iteration=0;iteration<iterations;++iteration) {
            const double weight = low+(high-low)*uniform(generator);
            for (std::size_t i=0;i<count;++i) {
                auto first = draw(generator), second = draw(generator);
                while (first == i) first = draw(generator);
                while (second == first || second == i) second = draw(generator);
                const auto forced = axis(generator);
                Point x = population[i].x;
                for (std::size_t j=0;j<n;++j) {
                    if (j != forced && uniform(generator) >= crossover) continue;
                    const double value = best.x[j]+weight*(population[first].x[j]-population[second].x[j]);
                    x[j] = value >= 0 && value <= 1 ? value : uniform(generator);
                }
                auto child = evaluate(std::move(x));
                if (child < best) best = child;
                if (child.loss <= population[i].loss) population[i] = std::move(child);
            }
            double mean = 0, variance = 0;
            for (const auto &candidate : population) mean += candidate.loss/count;
            if (!std::isfinite(mean)) continue;
            for (const auto &candidate : population) {
                double deviation = candidate.loss-mean;
                variance += deviation*deviation/count;
            }
            if (std::sqrt(variance) <= absolute+relative*std::abs(mean)) {
                converged = true;
                break;
            }
        }
        if (polish && std::isfinite(best.loss)) {
            const bool global_status = converged;
            best = std::min(best,simplex(best.x,Point(n,1e-10),1e-12,500));
            converged = global_status;
        }
        return best;
    }
};
}
