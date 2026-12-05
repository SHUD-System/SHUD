/* tests/test_flux_integral.cpp
 *
 * Unit test of the flux outputs of Print_Ctrl (#17), without a model run.
 * Drives Print_Ctrl as SHUD() does: AccumulateFlux(h / macro step) at every
 * interior node of a macro step (an accepted solver step that ends before
 * the macro step does), PrintData() at its end. Writes binary files to a
 * temporary directory outside the repository and reads them back.
 *
 * Cases:
 *   1. flux slot, one node per macro step: bit-identical to the old
 *      end-of-macro-step mean, sum(v) * tau / NumUpdate;
 *   2. flux slot, interior nodes: the integral sum(h * v) / macro step,
 *      times tau / NumUpdate, to round-off; equal values give the constant
 *      back to round-off;
 *   3. state slot, the same calls: bit-identical to the end-of-macro-step
 *      mean (AccumulateFlux does not touch it);
 *   4. a macro step without interior nodes after one with them gets weight
 *      1.0 again: bit-identical to the old formula.
 *
 * Build and run: `make test_flux_integral`.
 */

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <unistd.h>
#include "Model_Control.hpp"

namespace {

const int INTERVAL = 30;  /* output interval, min */
const double STEP = 10.;  /* macro step, min: three per output interval */
const int NVAR = 2;
/* Case 2 compares two summation orders of positive terms, each step off by
 * at most one rounding (2^-53 = 1.1e-16 relative), and the last weight
 * 1 - sum(w) against h_last / macro step, off by a few roundings; ten
 * operations bound the difference by about 1e-15 relative. */
const double REL_TOL = 1e-14;

/* End of an accepted solver step: its length (min) and the slot values. */
struct Node {
    double h;
    double v[NVAR];
};
/* Interior nodes, then the node at the end of the macro step. */
typedef std::vector<Node> MacroStep;
typedef std::vector<std::vector<double> > Records;

std::string g_dir;
int g_failures = 0;

/* Run one Print_Ctrl over `steps` and return the records it wrote. */
Records drive(const char *name, int iFlux, const std::vector<MacroStep> &steps) {
    const std::string base = g_dir + "/" + name;
    double x[NVAR] = {0., 0.};
    {
        Print_Ctrl p;
        p.Init(0, NVAR, base.c_str(), INTERVAL, x, iFlux);
        p.open_file(0, 1);
        double t = 0.;
        for (const MacroStep &m : steps) {
            for (size_t n = 0; n + 1 < m.size(); n++) {
                std::memcpy(x, m[n].v, sizeof x);
                p.AccumulateFlux(m[n].h / STEP);
            }
            std::memcpy(x, m.back().v, sizeof x);
            t += STEP;
            p.PrintData(1., t);
        }
    } /* the destructor closes the file */
    const std::string path = base + ".dat";
    std::vector<double> all;
    FILE *fp = std::fopen(path.c_str(), "rb");
    if (fp != NULL) {
        std::fseek(fp, 1024, SEEK_SET);
        double d;
        while (std::fread(&d, sizeof d, 1, fp) == 1) all.push_back(d);
        std::fclose(fp);
    }
    std::remove(path.c_str());
    /* StartTime, NumVar, the NumVar column ids, then records of time and
     * NumVar values. */
    Records records;
    for (size_t k = 2 + NVAR; k + NVAR + 1 <= all.size(); k += NVAR + 1) {
        records.push_back(std::vector<double>(all.begin() + k + 1, all.begin() + k + 1 + NVAR));
    }
    return records;
}

/* The output before #17: the mean of the values at the ends of the macro
 * steps, accumulated and scaled as PrintData() did. */
Records sampled(const std::vector<MacroStep> &steps, double tau) {
    Records records;
    std::vector<double> buffer(NVAR, 0.);
    int count = 0;
    for (size_t s = 0; s < steps.size(); s++) {
        count++;
        for (int i = 0; i < NVAR; i++) buffer[i] += steps[s].back().v[i];
        if ((s + 1) % (INTERVAL / (int)STEP) == 0) {
            for (int i = 0; i < NVAR; i++) buffer[i] *= tau / count;
            records.push_back(buffer);
            buffer.assign(NVAR, 0.);
            count = 0;
        }
    }
    return records;
}

/* sum over the nodes of h * v / macro step, times tau / macro steps per interval. */
Records integral(const std::vector<MacroStep> &steps, double tau) {
    Records records;
    std::vector<double> buffer(NVAR, 0.);
    const int per = INTERVAL / (int)STEP;
    for (size_t s = 0; s < steps.size(); s++) {
        for (const Node &node : steps[s]) {
            for (int i = 0; i < NVAR; i++) buffer[i] += node.h * node.v[i] / STEP;
        }
        if ((s + 1) % per == 0) {
            for (int i = 0; i < NVAR; i++) buffer[i] *= tau / per;
            records.push_back(buffer);
            buffer.assign(NVAR, 0.);
        }
    }
    return records;
}

void check(const char *name, bool ok, const char *detail) {
    std::printf("  %-62s %s%s%s\n", name, ok ? "PASS" : "FAIL", ok ? "" : ": ", ok ? "" : detail);
    if (!ok) g_failures++;
}

bool same_bits(const Records &a, const Records &b) {
    if (a.size() != b.size()) return false;
    for (size_t r = 0; r < a.size(); r++) {
        if (std::memcmp(a[r].data(), b[r].data(), NVAR * sizeof(double)) != 0) return false;
    }
    return true;
}

bool close_to(const Records &a, const Records &b) {
    if (a.size() != b.size()) return false;
    for (size_t r = 0; r < a.size(); r++) {
        for (int i = 0; i < NVAR; i++) {
            if (!(std::fabs(a[r][i] - b[r][i]) <= REL_TOL * std::fabs(b[r][i]))) return false;
        }
    }
    return true;
}

/* One node per macro step. */
MacroStep single(double a, double b) {
    MacroStep m;
    m.push_back(Node{STEP, {a, b}});
    return m;
}

/* Three solver steps of 2.5, 4 and 3.5 min. The weights 0.25 and 0.4 are
 * not both binary fractions, so 1 - sum(w) is not exactly 0.35. */
MacroStep three(double a, double b, double c) {
    MacroStep m;
    m.push_back(Node{2.5, {a, 10. * a}});
    m.push_back(Node{4.0, {b, 10. * b}});
    m.push_back(Node{3.5, {c, 10. * c}});
    return m;
}

}  // namespace

int main() {
    std::printf("=== test_flux_integral ===\n");
    const char *tmp = std::getenv("TMPDIR");
    std::string pattern = std::string(tmp != NULL && tmp[0] != '\0' ? tmp : "/tmp") + "/shud-flux-XXXXXX";
    std::vector<char> dir(pattern.begin(), pattern.end());
    dir.push_back('\0');
    if (mkdtemp(dir.data()) == NULL) {
        std::fprintf(stderr, "FAIL: cannot create a temporary directory from %s\n", pattern.c_str());
        return 1;
    }
    g_dir = dir.data();

    /* 1. One node per macro step: the old mean, bit for bit. */
    std::vector<MacroStep> one;
    const double v1[6] = {1.0e-3, 3.7e-4, 0.1, 2.0 / 3.0, 7.3e-9, 5.5e-2};
    for (int s = 0; s < 6; s++) one.push_back(single(v1[s], -v1[s] / 7.0));
    check("1 flux slot, one node per macro step == old mean (bits)",
          same_bits(drive("one", 1, one), sampled(one, 1440.)), "differs from sum(v) * tau / NumUpdate");

    /* 2. Interior nodes: the integral over the solver steps. */
    std::vector<MacroStep> sub;
    for (int s = 0; s < 6; s++) sub.push_back(three(1.0e-3 * (s + 1), 4.0e-3 / (s + 1), 2.5e-4 * (s + 3)));
    const Records written = drive("sub", 1, sub);
    check("2 flux slot, interior nodes == sum(h * v) / step (1e-14 rel)",
          close_to(written, integral(sub, 1440.)), "differs from the integral over the solver steps");
    check("2 ... and differs from the end-of-macro-step sample",
          !close_to(written, sampled(sub, 1440.)), "equals the sample: interior nodes were not used");
    std::vector<MacroStep> flat;
    for (int s = 0; s < 3; s++) flat.push_back(three(0.3, 0.3, 0.3));
    Records constant(1, std::vector<double>{0.3 * 1440., 3.0 * 1440.});
    check("2 flux slot, equal values at every node == the constant (1e-14 rel)",
          close_to(drive("flat", 1, flat), constant), "a constant flux is not written back");

    /* 3. State slot, the same calls: AccumulateFlux does not touch it. */
    check("3 state slot, interior calls == end-of-macro-step mean (bits)",
          same_bits(drive("state", 0, sub), sampled(sub, 1.)), "AccumulateFlux changed a state slot");

    /* 4. Interval with interior nodes, then one without: weight 1.0 again. */
    std::vector<MacroStep> reset;
    for (int s = 0; s < 3; s++) reset.push_back(three(1.0e-3, 2.0e-3, 3.0e-3 * (s + 1)));
    for (int s = 0; s < 3; s++) reset.push_back(single(0.1 * (s + 1) / 3.0, 7.0e-5 * (s + 2)));
    const Records both = drive("reset", 1, reset);
    const std::vector<MacroStep> second(reset.begin() + 3, reset.end());
    check("4 one-node interval after an interior-node one == old mean (bits)",
          both.size() == 2 && same_bits(Records(both.begin() + 1, both.end()), sampled(second, 1440.)),
          "the interior weights of the first interval leaked into the second");

    rmdir(g_dir.c_str());
    if (g_failures) {
        std::printf("FAIL: %d case(s)\n", g_failures);
        return 1;
    }
    std::printf("PASS: flux outputs integrate over the solver steps; states and one-step macro steps unchanged\n");
    return 0;
}
