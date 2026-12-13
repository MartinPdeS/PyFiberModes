#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace modes {
// Hungarian shortest augmenting paths for square modal overlap matrices.
// Column zero is the unmatched sentinel. Each augmentation preserves
// the optimal matching for the rows visited so far.
inline void assign_modes(std::span<const std::complex<double>> overlaps,
                         std::span<std::size_t> order) {
    const auto n = order.size();
    if (!n) return;
    if (n > overlaps.size()/n || overlaps.size() != n*n)
        throw std::invalid_argument("expected square overlap matrix");
    std::vector<double> cost(overlaps.size());
    for (std::size_t i = 0; i < cost.size(); ++i) {
        cost[i] = -std::abs(overlaps[i]);
        if (!std::isfinite(cost[i])) throw std::invalid_argument("nonfinite overlap");
    }

    std::vector<double> row_price(n+1), column_price(n+1), slack(n+1);
    std::vector<std::size_t> match(n+1), parent(n+1);
    std::vector<bool> visited(n+1);
    for (std::size_t row = 1; row <= n; ++row) {
        match[0] = row;
        std::fill(visited.begin(), visited.end(), false);
        std::fill(slack.begin(), slack.end(), std::numeric_limits<double>::infinity());
        std::size_t column = 0;
        do {
            visited[column] = true;
            const auto active = match[column];
            double step = std::numeric_limits<double>::infinity();
            std::size_t next = 0;
            for (std::size_t j = 1; j <= n; ++j) {
                if (visited[j]) continue;
                const double reduced = cost[(active-1)*n+j-1] - row_price[active] - column_price[j];
                if (reduced < slack[j]) {
                    slack[j] = reduced;
                    parent[j] = column;
                }
                if (slack[j] < step) {
                    step = slack[j];
                    next = j;
                }
            }
            if (!std::isfinite(step)) throw std::overflow_error("overlap cost overflow");
            for (std::size_t j = 0; j <= n; ++j) {
                if (visited[j]) {
                    row_price[match[j]] += step;
                    column_price[j] -= step;
                } else slack[j] -= step;
            }
            column = next;
        } while (match[column]);
        do {
            const auto previous = parent[column];
            match[column] = match[previous];
            column = previous;
        } while (column);
    }
    for (std::size_t j = 1; j <= n; ++j) order[match[j]-1] = j-1;
}
}
