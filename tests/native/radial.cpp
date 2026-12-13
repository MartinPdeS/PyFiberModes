#include "operator.h"
#include <array>

int main() {
    std::array<double, 2> index{1.5, 1.4}, diagonal{};
    std::array<double, 1> upper{};
    radial::assemble(index, 2 * std::numbers::pi, 1, 0, diagonal, upper);
    if (std::abs(diagonal[0] - .25) > 1e-14 || std::abs(upper[0] - 2/std::sqrt(3.)) > 1e-14)
        return 1;
    const std::array<double,3> main_diagonal{2,2,2};
    const std::array<double,2> off_diagonal{1,1};
    const auto pair = radial::eigenpair(main_diagonal,off_diagonal,2);
    if (std::abs(pair.value-(2+std::sqrt(2.)))>1e-12 || pair.residual>1e-12)
        return 2;
    return 0;
}
