// Test suite for the Amer Karim Kepler Solver.
//
// Plain C++ with a tiny check macro: no external test framework, so the suite
// builds anywhere a compiler exists. Exit code is non-zero if any check failed.
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "kepler.hpp"

namespace {

int g_failures = 0;
int g_checks = 0;

void check(bool ok, const std::string& what, int line) {
    ++g_checks;
    if (!ok) {
        ++g_failures;
        std::printf("  FAIL line %d: %s\n", line, what.c_str());
    }
}

void checkNear(double got, double want, double tol, const std::string& what, int line) {
    ++g_checks;
    if (!(std::fabs(got - want) <= tol)) {
        ++g_failures;
        std::printf("  FAIL line %d: %s (got %.17g, want %.17g, tol %g)\n", line, what.c_str(), got,
                    want, tol);
    }
}

#define CHECK(cond) check((cond), #cond, __LINE__)
#define CHECK_NEAR(got, want, tol) checkNear((got), (want), (tol), #got " ~= " #want, __LINE__)

void testKnownEccentricAnomaly() {
    kepler::Status st;
    const kepler::Solution s = kepler::solveElliptic(1.0, 0.5, 1e-14, 100, &st);
    CHECK(st.ok());
    CHECK(s.converged);
    // Reference: E - 0.5 sin E = 1 solved independently in high precision.
    CHECK_NEAR(s.E, 1.49870113351787, 1e-12);
    CHECK(std::fabs(s.E - 0.5 * std::sin(s.E) - 1.0) < 1e-13);
    CHECK(s.iterations > 0 && s.iterations <= 15);
    CHECK(!s.log.empty());
}

void testCircularOrbitIsTrivial() {
    const kepler::Solution s = kepler::solveElliptic(1.234, 0.0);
    CHECK(s.converged);
    CHECK_NEAR(s.E, 1.234, 1e-14);
}

void testHighEccentricity() {
    for (double e : {0.9, 0.99, 0.999, 0.9999}) {
        for (double M : {0.0, 0.01, 0.5, 1.0, 3.0, 6.2}) {
            kepler::Status st;
            const kepler::Solution s = kepler::solveElliptic(M, e, 1e-12, 200, &st);
            CHECK(st.ok());
            CHECK(s.converged);
            CHECK(std::fabs(s.E - e * std::sin(s.E) - M) < 1e-11);
        }
    }
}

void testAngleReduction() {
    // M and M + 2 pi must give the same anomaly.
    const double a = kepler::solveElliptic(0.7, 0.3).E;
    const double b = kepler::solveElliptic(0.7 + 2.0 * M_PI, 0.3).E;
    const double c = kepler::solveElliptic(0.7 - 4.0 * M_PI, 0.3).E;
    CHECK_NEAR(a, b, 1e-12);
    CHECK_NEAR(a, c, 1e-12);
}

void testResidualNeverGrows() {
    // The log must show a solve actually converging, not just claiming it.
    const kepler::Solution s = kepler::solveElliptic(2.0, 0.8, 1e-13, 100);
    double prev = std::fabs(s.log.front().residual);
    for (const kepler::Step& step : s.log) {
        const double now = std::fabs(step.residual);
        CHECK(now <= prev + 1e-12);
        prev = now;
    }
}

void testRadiusAndAnomaly() {
    const double a = 2.0, e = 0.25;
    CHECK_NEAR(kepler::radius(a, e, 0.0), a * (1.0 - e), 1e-15);
    CHECK_NEAR(kepler::radius(a, e, M_PI), a * (1.0 + e), 1e-15);
    CHECK_NEAR(kepler::trueAnomaly(e, M_PI), M_PI, 1e-12);
    CHECK_NEAR(kepler::trueAnomaly(0.0, 0.7), 0.7, 1e-12);
}

void testPeriodAndMeanMotion() {
    // a = 1 with mu = 4 pi^2 is a one-year orbit in these units.
    CHECK_NEAR(kepler::orbitalPeriod(1.0, 4.0 * M_PI * M_PI), 1.0, 1e-12);
    CHECK_NEAR(kepler::meanMotion(1.0, 4.0 * M_PI * M_PI), 2.0 * M_PI, 1e-12);
    CHECK_NEAR(kepler::meanAnomalyAtTime(0.25, 0.0, 1.0, 4.0 * M_PI * M_PI), 0.5 * M_PI, 1e-12);
}

void testVisVivaMatchesVelocity() {
    const double a = 3.0, e = 0.4, mu = 7.5;
    for (double E : {0.0, 0.5, 1.5, 3.0, 5.0}) {
        const kepler::Vec2 p = kepler::position(a, e, E);
        const kepler::Vec2 v = kepler::velocity(a, e, E, mu);
        const double r = std::sqrt(p.x * p.x + p.y * p.y);
        const double v2 = v.x * v.x + v.y * v.y;
        CHECK_NEAR(r, kepler::radius(a, e, E), 1e-12);
        CHECK_NEAR(v2, kepler::visViva(r, a, mu), 1e-10);
    }
}

void testVelocityIsDerivativeOfPosition() {
    // Numerically differentiate the position with respect to time and compare with
    // the velocity function: this checks the two are consistent physics, not just
    // two formulas that happen to compile.
    const double a = 2.5, e = 0.3, mu = 4.0;
    const double n = kepler::meanMotion(a, mu);
    const double dt = 1e-7;
    for (double M : {0.2, 1.0, 2.5, 4.0}) {
        const double E = kepler::solveElliptic(M, e).E;
        const double E2 = kepler::solveElliptic(M + n * dt, e).E;
        const kepler::Vec2 p1 = kepler::position(a, e, E);
        const kepler::Vec2 p2 = kepler::position(a, e, E2);
        const kepler::Vec2 v = kepler::velocity(a, e, E, mu);
        CHECK_NEAR((p2.x - p1.x) / dt, v.x, 1e-4);
        CHECK_NEAR((p2.y - p1.y) / dt, v.y, 1e-4);
    }
}

void testHyperbolicCase() {
    kepler::Status st;
    const kepler::Solution s = kepler::solveHyperbolic(1.0, 1.5, 1e-12, 200, &st);
    CHECK(st.ok());
    CHECK(s.converged);
    CHECK(std::fabs(1.5 * std::sinh(s.E) - s.E - 1.0) < 1e-12);
    CHECK(s.E > 0.0);

    const kepler::Solution neg = kepler::solveHyperbolic(-1.0, 1.5);
    CHECK(neg.converged);
    CHECK(std::fabs(1.5 * std::sinh(neg.E) - neg.E + 1.0) < 1e-12);
    CHECK_NEAR(neg.E, -s.E, 1e-12);  // odd symmetry
}

void testErrorPaths() {
    kepler::Status st;
    kepler::solveElliptic(1.0, -0.1, 1e-12, 100, &st);
    CHECK(st.code == kepler::Error::BadEccentricity);
    kepler::solveElliptic(1.0, 1.0, 1e-12, 100, &st);
    CHECK(st.code == kepler::Error::BadEccentricity);
    kepler::solveElliptic(1.0, 0.5, 0.0, 100, &st);
    CHECK(st.code == kepler::Error::BadTolerance);
    kepler::solveElliptic(1.0, 0.5, 1e-12, 0, &st);
    CHECK(st.code == kepler::Error::BadIterationLimit);
    kepler::solveHyperbolic(1.0, 1.0, 1e-12, 100, &st);
    CHECK(st.code == kepler::Error::BadEccentricity);
    kepler::solveHyperbolic(1.0, 0.5, 1e-12, 100, &st);
    CHECK(st.code == kepler::Error::BadEccentricity);
    CHECK(std::string(kepler::errorName(kepler::Error::NotConverged)) == "not converged");
}

void testIterationLimitIsReported() {
    kepler::Status st;
    const kepler::Solution s = kepler::solveElliptic(1.0, 0.9, 1e-16, 2, &st);
    CHECK(!s.converged);
    CHECK(st.code == kepler::Error::NotConverged);
}

void testLegacyInterface() {
    CHECK_NEAR(kepler::solveKepler(1.0, 0.5), 1.49870113351787, 1e-11);
    bool threw = false;
    try {
        kepler::solveKepler(1.0, 1.5);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    CHECK(threw);
}

void testNoNaNAnywhere() {
    for (double e : {0.0, 0.2, 0.7, 0.95, 0.9999}) {
        for (int i = 0; i < 40; ++i) {
            const double M = 6.3 * i / 39.0;
            const kepler::Solution s = kepler::solveElliptic(M, e, 1e-12, 200);
            CHECK(std::isfinite(s.E));
            for (const kepler::Step& step : s.log) {
                CHECK(std::isfinite(step.E));
                CHECK(std::isfinite(step.residual));
                CHECK(std::isfinite(step.delta));
            }
        }
    }
}

void testFullOrbitSweep() {
    // 360 mean anomalies at e = 0.99: every one must converge to a real root.
    int worst = 0;
    for (int i = 0; i < 360; ++i) {
        const double M = 2.0 * M_PI * i / 360.0;
        const kepler::Solution s = kepler::solveElliptic(M, 0.99, 1e-12, 100);
        CHECK(s.converged);
        CHECK(std::fabs(s.E - 0.99 * std::sin(s.E) - M) < 1e-11);
        if (s.iterations > worst) worst = s.iterations;
    }
    CHECK(worst <= 20);
}

}  // namespace

int main() {
    struct Test {
        const char* name;
        void (*fn)();
    };
    const Test tests[] = {
        {"known eccentric anomaly", testKnownEccentricAnomaly},
        {"circular orbit", testCircularOrbitIsTrivial},
        {"high eccentricity", testHighEccentricity},
        {"angle reduction", testAngleReduction},
        {"residual never grows", testResidualNeverGrows},
        {"radius and true anomaly", testRadiusAndAnomaly},
        {"period and mean motion", testPeriodAndMeanMotion},
        {"vis-viva matches velocity", testVisVivaMatchesVelocity},
        {"velocity is d(position)/dt", testVelocityIsDerivativeOfPosition},
        {"hyperbolic case", testHyperbolicCase},
        {"error paths", testErrorPaths},
        {"iteration limit is reported", testIterationLimitIsReported},
        {"legacy interface", testLegacyInterface},
        {"no NaN anywhere", testNoNaNAnywhere},
        {"full orbit sweep at e = 0.99", testFullOrbitSweep},
    };
    for (const Test& t : tests) {
        const int before = g_failures;
        t.fn();
        std::printf("%s %s\n", (g_failures == before) ? "ok  " : "FAIL", t.name);
    }
    std::printf("\n%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
