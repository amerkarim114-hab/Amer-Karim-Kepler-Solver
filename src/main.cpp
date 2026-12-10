// kepler-cli - command line front end for the Amer Karim Kepler Solver.
//
//   kepler-cli --e 0.5 --M 1.0 --a 1.0 --mu 1.0
//   kepler-cli --e 0.5 --M 1.0 --json
//   kepler-cli --sweep --samples 90 --json      (one full orbit at several e values)
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "kepler.hpp"

namespace {

void usage() {
    std::puts(
        "usage: kepler-cli [--e E] [--M MEAN_ANOMALY] [--a SEMI_MAJOR] [--mu MU] [--tol TOL]\n"
        "                  [--json] [--sweep] [--samples N]\n"
        "\n"
        "Solves Kepler's equation M = E - e sin E and reports the eccentric anomaly,\n"
        "radius, true anomaly and speed. --sweep samples one full orbit at e = 0.1,\n"
        "0.5 and 0.9, which is what the demo page plots.");
}

struct Args {
    double e = 0.5;
    double M = 1.0;
    double a = 1.0;
    double mu = 1.0;
    double tol = 1e-12;
    bool json = false;
    bool sweep = false;
    int samples = 90;
};

bool parse(int argc, char** argv, Args& out) {
    for (int i = 1; i < argc; ++i) {
        const std::string k = argv[i];
        auto value = [&](double& dst) {
            if (i + 1 >= argc) return false;
            dst = std::atof(argv[++i]);
            return true;
        };
        if (k == "--e") { if (!value(out.e)) return false; }
        else if (k == "--M") { if (!value(out.M)) return false; }
        else if (k == "--a") { if (!value(out.a)) return false; }
        else if (k == "--mu") { if (!value(out.mu)) return false; }
        else if (k == "--tol") { if (!value(out.tol)) return false; }
        else if (k == "--json") { out.json = true; }
        else if (k == "--sweep") { out.sweep = true; }
        else if (k == "--samples") {
            if (i + 1 >= argc) return false;
            out.samples = std::atoi(argv[++i]);
        } else if (k == "--help" || k == "-h") {
            usage();
            std::exit(0);
        } else {
            std::fprintf(stderr, "unknown argument %s\n", k.c_str());
            return false;
        }
    }
    return true;
}

int runSingle(const Args& args) {
    kepler::Status st;
    const kepler::Solution sol = kepler::solveElliptic(args.M, args.e, args.tol, 100, &st);
    if (!st.ok()) {
        std::fprintf(stderr, "error: %s (%s)\n", st.message, kepler::errorName(st.code));
        return 2;
    }
    const double r = kepler::radius(args.a, args.e, sol.E);
    const double nu = kepler::trueAnomaly(args.e, sol.E);
    const double v = std::sqrt(kepler::visViva(r, args.a, args.mu));
    const double T = kepler::orbitalPeriod(args.a, args.mu);
    const kepler::Vec2 p = kepler::position(args.a, args.e, sol.E);

    if (args.json) {
        std::printf(
            "{\"e\":%.17g,\"M\":%.17g,\"E\":%.17g,\"residual\":%.3e,\"iterations\":%d,"
            "\"converged\":%s,\"r\":%.17g,\"trueAnomaly\":%.17g,\"speed\":%.17g,"
            "\"period\":%.17g,\"x\":%.17g,\"y\":%.17g}\n",
            args.e, args.M, sol.E, sol.residual, sol.iterations,
            sol.converged ? "true" : "false", r, nu, v, T, p.x, p.y);
        return sol.converged ? 0 : 1;
    }

    std::printf("Kepler's equation: M = E - e sin E\n");
    std::printf("  e = %.6f, M = %.6f rad, a = %.6f, mu = %.6g\n", args.e, args.M, args.a, args.mu);
    std::printf("%5s %20s %14s %12s\n", "iter", "E", "residual", "step");
    for (const kepler::Step& s : sol.log) {
        std::printf("%5d %20.12f %14.3e %12.3e\n", s.n, s.E, s.residual, s.delta);
    }
    std::printf("  E        = %.15f rad\n", sol.E);
    std::printf("  residual = %.3e after %d iterations (%s)\n", sol.residual, sol.iterations,
                sol.converged ? "converged" : "NOT converged");
    std::printf("  r        = %.12f\n", r);
    std::printf("  true anomaly = %.12f rad (%.6f deg)\n", nu, nu * 180.0 / M_PI);
    std::printf("  speed    = %.12f\n", v);
    std::printf("  period   = %.12f\n", T);
    std::printf("  position = (%.12f, %.12f)\n", p.x, p.y);
    return sol.converged ? 0 : 1;
}

int runSweep(const Args& args) {
    struct Point {
        double M, E, r, nu, x, y;
    };
    struct Orbit {
        double e;
        int maxIterations;
        double period, periapsis, apoapsis, rmin, rmax;
        std::vector<Point> points;
    };

    const double eValues[] = {0.1, 0.5, 0.9};
    const double T = kepler::orbitalPeriod(args.a, args.mu);
    std::vector<Orbit> orbits;
    for (double e : eValues) {
        Orbit o;
        o.e = e;
        o.period = T;
        o.periapsis = args.a * (1.0 - e);
        o.apoapsis = args.a * (1.0 + e);
        o.maxIterations = 0;
        o.rmin = 1e300;
        o.rmax = -1e300;
        for (int i = 0; i < args.samples; ++i) {
            const double M = 2.0 * M_PI * static_cast<double>(i) / args.samples;
            kepler::Status st;
            const kepler::Solution sol = kepler::solveElliptic(M, e, args.tol, 100, &st);
            if (!st.ok()) {
                std::fprintf(stderr, "sweep failed at e=%g M=%g: %s\n", e, M, st.message);
                return 2;
            }
            if (sol.iterations > o.maxIterations) o.maxIterations = sol.iterations;
            const double r = kepler::radius(args.a, e, sol.E);
            const kepler::Vec2 pos = kepler::position(args.a, e, sol.E);
            o.points.push_back(Point{M, sol.E, r, kepler::trueAnomaly(e, sol.E), pos.x, pos.y});
            if (r < o.rmin) o.rmin = r;
            if (r > o.rmax) o.rmax = r;
        }
        orbits.push_back(o);
    }

    if (args.json) {
        std::printf("{\"mu\":%.17g,\"a\":%.17g,\"samples\":%d,\"orbits\":[", args.mu, args.a,
                    args.samples);
        for (size_t k = 0; k < orbits.size(); ++k) {
            const Orbit& o = orbits[k];
            if (k) std::printf(",");
            std::printf("{\"e\":%.17g,\"maxIterations\":%d,\"period\":%.17g,"
                        "\"periapsis\":%.12f,\"apoapsis\":%.12f,\"rmin\":%.12f,"
                        "\"rmax\":%.12f,\"points\":[",
                        o.e, o.maxIterations, o.period, o.periapsis, o.apoapsis, o.rmin, o.rmax);
            for (size_t j = 0; j < o.points.size(); ++j) {
                const Point& p = o.points[j];
                std::printf("%s{\"M\":%.10f,\"E\":%.12f,\"r\":%.12f,\"nu\":%.12f,"
                            "\"x\":%.12f,\"y\":%.12f}",
                            (j ? "," : ""), p.M, p.E, p.r, p.nu, p.x, p.y);
            }
            std::printf("]}");
        }
        std::printf("]}\n");
        return 0;
    }

    for (const Orbit& o : orbits) {
        std::printf("e = %.2f: worst case %d iterations, period %.6f, r from %.6f to %.6f\n", o.e,
                    o.maxIterations, o.period, o.rmin, o.rmax);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    Args args;
    if (!parse(argc, argv, args)) {
        usage();
        return 2;
    }
    if (args.e < 0.0 || args.e >= 1.0) {
        std::fprintf(stderr, "error: elliptic Kepler needs 0 <= e < 1, got %g\n", args.e);
        return 2;
    }
    if (args.samples < 4) {
        std::fprintf(stderr, "error: --samples must be at least 4\n");
        return 2;
    }
    return args.sweep ? runSweep(args) : runSingle(args);
}
