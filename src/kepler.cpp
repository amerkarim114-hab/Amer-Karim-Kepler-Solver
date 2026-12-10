// Amer Karim Kepler Solver - implementation.
#include "kepler.hpp"

#include <cmath>
#include <stdexcept>

namespace kepler {
namespace {

constexpr double kTwoPi = 6.283185307179586476925286766559;

double reduceAngle(double M) {
    M = std::fmod(M, kTwoPi);
    if (M < 0.0) M += kTwoPi;
    return M;
}

// Safeguarded Newton for a function that is increasing on [lo, hi] and has
// exactly one root there. The bracket is narrowed every iteration, so the
// result is guaranteed as long as the initial bracket contains the root.
struct BracketSolve {
    double x = 0.0;
    double residual = 0.0;
    int iterations = 0;
    bool converged = false;
    std::vector<Step> log;
};

template <typename F, typename DF>
BracketSolve safeguardedNewton(double lo, double hi, double fLo, double fHi, F f, DF df,
                               double tol, int maxIter) {
    BracketSolve out;
    double x = 0.5 * (lo + hi);
    for (int i = 1; i <= maxIter; ++i) {
        const double fx = f(x);
        if (fx == 0.0) {
            out.x = x;
            out.residual = 0.0;
            out.iterations = i;
            out.converged = true;
            out.log.push_back(Step{i, x, 0.0, 0.0});
            return out;
        }
        // Keep the bracket honest: shrink it around x using the sign of f(x).
        if ((fx > 0.0) == (fHi > 0.0)) {
            hi = x;
            fHi = fx;
        } else {
            lo = x;
            fLo = fx;
        }
        (void)fLo;

        double next = x - fx / df(x);
        // A Newton step that leaves the bracket (or lands on a non-finite value)
        // is replaced by a bisection step, which cannot leave it.
        if (!(next > lo && next < hi) || !std::isfinite(next)) {
            next = 0.5 * (lo + hi);
        }
        const double delta = std::fabs(next - x);
        out.log.push_back(Step{i, x, fx, delta});
        out.x = x;
        out.residual = fx;
        out.iterations = i;
        if (delta <= tol || std::fabs(fx) <= tol) {
            out.converged = true;
            out.residual = f(x);
            return out;
        }
        x = next;
    }
    out.x = x;
    out.residual = f(x);
    return out;
}

}  // namespace

const char* errorName(Error code) {
    switch (code) {
        case Error::None: return "none";
        case Error::BadEccentricity: return "bad eccentricity";
        case Error::BadTolerance: return "bad tolerance";
        case Error::BadIterationLimit: return "bad iteration limit";
        case Error::NotConverged: return "not converged";
    }
    return "unknown";
}

Solution solveElliptic(double M, double e, double tol, int maxIter, Status* status) {
    Solution sol;
    auto fail = [&](Error code, const char* msg) {
        if (status) *status = Status{code, msg};
        return sol;
    };
    if (!(e >= 0.0 && e < 1.0)) return fail(Error::BadEccentricity, "elliptic case needs 0 <= e < 1");
    if (!(tol > 0.0)) return fail(Error::BadTolerance, "tolerance must be positive");
    if (maxIter < 1) return fail(Error::BadIterationLimit, "iteration limit must be at least 1");
    if (!std::isfinite(M)) return fail(Error::BadEccentricity, "mean anomaly must be finite");

    const double m = reduceAngle(M);
    // E - e sin E is increasing in E and sin E is bounded by 1, so the root lies in
    // [m - e, m + e]. That bracket holds at every eccentricity, including 0.999.
    const double lo = m - e;
    const double hi = m + e;
    auto f = [&](double E) { return E - e * std::sin(E) - m; };
    auto df = [&](double E) { return 1.0 - e * std::cos(E); };

    const BracketSolve r = safeguardedNewton(lo, hi, f(lo), f(hi), f, df, tol, maxIter);
    sol.E = r.x;
    sol.residual = r.residual;
    sol.iterations = r.iterations;
    sol.converged = r.converged;
    sol.log = r.log;
    if (!r.converged) {
        if (status) *status = Status{Error::NotConverged, "iteration limit reached"};
    } else if (status) {
        *status = Status{};
    }
    return sol;
}

Solution solveHyperbolic(double M, double e, double tol, int maxIter, Status* status) {
    Solution sol;
    auto fail = [&](Error code, const char* msg) {
        if (status) *status = Status{code, msg};
        return sol;
    };
    if (!(e > 1.0)) return fail(Error::BadEccentricity, "hyperbolic case needs e > 1");
    if (!(tol > 0.0)) return fail(Error::BadTolerance, "tolerance must be positive");
    if (maxIter < 1) return fail(Error::BadIterationLimit, "iteration limit must be at least 1");
    if (!std::isfinite(M)) return fail(Error::BadEccentricity, "mean anomaly must be finite");

    auto f = [&](double H) { return e * std::sinh(H) - H - M; };
    auto df = [&](double H) { return e * std::cosh(H) - 1.0; };

    // e sinh H - H is odd and increasing, so a bracket is found by doubling.
    double hi = 1.0;
    if (M < 0.0) {
        while (f(-hi) > 0.0 && hi < 1e9) hi *= 2.0;
        const BracketSolve r = safeguardedNewton(-hi, 0.0, f(-hi), f(0.0), f, df, tol, maxIter);
        sol.E = r.x; sol.residual = r.residual; sol.iterations = r.iterations;
        sol.converged = r.converged; sol.log = r.log;
    } else {
        while (f(hi) < 0.0 && hi < 1e9) hi *= 2.0;
        const BracketSolve r = safeguardedNewton(0.0, hi, f(0.0), f(hi), f, df, tol, maxIter);
        sol.E = r.x; sol.residual = r.residual; sol.iterations = r.iterations;
        sol.converged = r.converged; sol.log = r.log;
    }
    if (!sol.converged) {
        if (status) *status = Status{Error::NotConverged, "iteration limit reached"};
    } else if (status) {
        *status = Status{};
    }
    return sol;
}

double solveKepler(double M, double e) {
    Status st;
    const Solution s = solveElliptic(M, e, 1e-14, 200, &st);
    if (st.code == Error::BadEccentricity) throw std::invalid_argument("0 <= e < 1");
    if (!s.converged) throw std::runtime_error("Kepler solve did not converge");
    return s.E;
}

double radius(double a, double e, double E) { return a * (1.0 - e * std::cos(E)); }

double trueAnomaly(double e, double E) {
    const double c = std::cos(E) - e;
    const double s = std::sqrt(1.0 - e * e) * std::sin(E);
    return std::atan2(s, c);
}

double orbitalPeriod(double a, double mu) {
    if (!(a > 0.0) || !(mu > 0.0)) throw std::invalid_argument("period needs a > 0 and mu > 0");
    return kTwoPi * std::sqrt(a * a * a / mu);
}

double meanMotion(double a, double mu) {
    if (!(a > 0.0) || !(mu > 0.0)) throw std::invalid_argument("mean motion needs a > 0 and mu > 0");
    return std::sqrt(mu / (a * a * a));
}

double meanAnomalyAtTime(double t, double M0, double a, double mu) {
    return M0 + meanMotion(a, mu) * t;
}

double visViva(double r, double a, double mu) {
    if (!(r > 0.0)) throw std::invalid_argument("vis-viva needs r > 0");
    return mu * (2.0 / r - 1.0 / a);
}

Vec2 position(double a, double e, double E) {
    return Vec2{a * (std::cos(E) - e), a * std::sqrt(1.0 - e * e) * std::sin(E)};
}

Vec2 velocity(double a, double e, double E, double mu) {
    if (!(a > 0.0) || !(mu > 0.0)) throw std::invalid_argument("velocity needs a > 0 and mu > 0");
    const double n = meanMotion(a, mu);
    const double d = 1.0 - e * std::cos(E);
    return Vec2{-a * n * std::sin(E) / d, a * n * std::sqrt(1.0 - e * e) * std::cos(E) / d};
}

}  // namespace kepler
