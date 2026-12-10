// Amer Karim Kepler Solver - Kepler's equation for elliptic and hyperbolic orbits.
//
// The elliptic case:  M = E - e sin E      (0 <= e < 1)
// The hyperbolic case: M = e sinh H - H    (e > 1)
//
// Both are solved with a safeguarded Newton iteration: the iterate is kept inside
// a bracket that always contains the root, so it converges from any starting guess
// and never wanders off, while still converging quadratically near the root.
#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace kepler {

// One iteration of a solve, kept so callers can see the convergence instead of
// trusting it.
struct Step {
    int n = 0;          // iteration number, starting at 1
    double E = 0.0;     // the anomaly after this step (E for elliptic, H for hyperbolic)
    double residual = 0.0;  // equation value at that point, should fall towards 0
    double delta = 0.0;     // size of the step taken to get here
};

struct Solution {
    double E = 0.0;         // eccentric anomaly E, or hyperbolic anomaly H
    double residual = 0.0;  // E - e sin E - M  (or e sinh H - H - M)
    int iterations = 0;
    bool converged = false;
    std::vector<Step> log;
};

enum class Error {
    None = 0,
    BadEccentricity,   // e outside the range the case allows
    BadTolerance,      // tol <= 0
    BadIterationLimit, // maxIter < 1
    NotConverged,      // hit the iteration limit
};

// Small value type instead of exceptions, so the library is usable in embedded
// code. `ok()` is the usual check; `message` is a short fixed string.
struct Status {
    Error code = Error::None;
    const char* message = "";

    bool ok() const { return code == Error::None; }
};

const char* errorName(Error code);

// Elliptic Kepler equation. M is in radians and is reduced to [0, 2*pi) first.
// e must satisfy 0 <= e < 1. `status` may be null.
Solution solveElliptic(double M, double e, double tol = 1e-12, int maxIter = 100,
                       Status* status = nullptr);

// Hyperbolic Kepler equation. e must be > 1. M may have either sign.
Solution solveHyperbolic(double M, double e, double tol = 1e-12, int maxIter = 200,
                         Status* status = nullptr);

// The original one-line interface, kept so existing callers still work: returns E
// and throws std::invalid_argument when e is out of range. Prefer solveElliptic.
double solveKepler(double M, double e);

// Radius from the focus: r = a (1 - e cos E). Valid for the elliptic case.
double radius(double a, double e, double E);

// True anomaly (angle from periapsis, radians) for an elliptic orbit.
double trueAnomaly(double e, double E);

// Orbital period of an ellipse: T = 2 pi sqrt(a^3 / mu).
double orbitalPeriod(double a, double mu);

// Mean motion n = sqrt(mu / a^3), radians per second.
double meanMotion(double a, double mu);

// Mean anomaly after time t, starting from M0 at t = 0.
double meanAnomalyAtTime(double t, double M0, double a, double mu);

// Vis-viva: v^2 = mu (2/r - 1/a).
double visViva(double r, double a, double mu);

struct Vec2 {
    double x = 0.0;
    double y = 0.0;
};

// Position relative to the focus, periapsis along +x.
Vec2 position(double a, double e, double E);

// Velocity for the elliptic case, same frame.
Vec2 velocity(double a, double e, double E, double mu);

}  // namespace kepler
