#include "bessel.h"
#include <array>

int main() {
    using namespace bessel;
    std::array<double, 2> zeros{};
    positive_zeros(0, zeros);
    if (std::abs(zeros[0] - 2.404825557695773) > 1e-14 ||
        std::abs(zeros[1] - 5.520078110286311) > 1e-14) return 1;

    const Complex z(1.3, -0.75);
    const auto wronskian = value(Kind::I, 2, z) * evaluate(Kind::K, 2, z, true)
                         - evaluate(Kind::I, 2, z, true) * value(Kind::K, 2, z);
    if (!(std::abs(z * wronskian + 1.0) < 1e-13)) return 2;
    const auto hankel = value(Kind::J, 1, z) + Complex(0, 1) * value(Kind::Y, 1, z);
    return std::abs(hankel - value(Kind::H, 1, z)) < 1e-13 ? 0 : 3;
}
