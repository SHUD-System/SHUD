/* tests/test_satkfun.cpp
 *
 * Standalone unit test for saturated conductivity ratio.
 *
 * Checks the closed-form expression at n = 2, the
 * result range [0, 1], and monotonicity with saturation.
 *
 * Build and run: make test_satkfun.
 */

#include <cmath>
#include <cstdio>

#include "Equations.hpp"

int main(){
    const double tolerance = 1e-14;
    const double n_values[] = {1.01, 1.1, 1.5, 2.0, 3.0, 6.0};

    std::printf("=== test_satkfun ===\n");

    for (int i = 1; i <= 990; ++i){
        const double s = i / 1000.0;
        const double t = 1.0 - std::sqrt(1.0 - s * s);
        const double expected = std::sqrt(s) * t * t;
        const double actual = satKfun(s, 2.0);

        if (!std::isfinite(actual) ||
            std::fabs(actual - expected) > tolerance){
            std::fprintf(stderr,
                         "FAIL: closed form at s=%.17g: "
                         "expected %.17g, got %.17g\n",
                         s, expected, actual);
            return 1;
        }
    }

    for (double n : n_values){
        double previous = 0.0;

        for (int i = 1; i <= 990; ++i){
            const double s = i / 1000.0;
            const double actual = satKfun(s, n);

            if (!std::isfinite(actual) ||
                actual < 0.0 || actual > 1.0){
                std::fprintf(stderr,
                             "FAIL: range at n=%.17g, "
                             "s=%.17g: %.17g\n",
                             n, s, actual);
                return 1;
            }

            if (actual + tolerance < previous){
                std::fprintf(stderr,
                             "FAIL: monotonicity at n=%.17g, "
                             "s=%.17g: %.17g < %.17g\n",
                             n, s, actual, previous);
                return 1;
            }

            previous = actual;
        }
    }

    std::printf("PASS: closed form, range and monotonicity\n");
    return 0;
}
