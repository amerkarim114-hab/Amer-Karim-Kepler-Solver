<!-- ak-author -->
<p align="center">
  <a href="https://eng-amer-karim.vercel.app"><img src="author.png" width="88" height="88" alt="Eng. Amer Karim"></a><br>
  <a href="https://eng-amer-karim.vercel.app"><b>Eng. Amer Karim</b> — Senior 2027 · One Day or Day One</a>
</p>

---

# Amer Karim Kepler Solver

Kepler's equation for elliptic and hyperbolic orbits, in C++17, for physics and orbital mechanics work: given a mean anomaly `M` and an eccentricity `e`, find the eccentric anomaly `E`, the radius, the true anomaly and the velocity.

[![CI](https://github.com/amerkarim114-hab/Amer-Karim-Kepler-Solver/actions/workflows/ci.yml/badge.svg)](https://github.com/amerkarim114-hab/Amer-Karim-Kepler-Solver/actions/workflows/ci.yml)

**Live demo:** https://amerkarim114-hab.github.io/Amer-Karim-Kepler-Solver/ - the distance from the Sun over one full orbit at three eccentricities, plotted from the compiled program's own JSON output.

## The equation

For an ellipse:

```
M = E - e sin E        (0 <= e < 1)
```

For a hyperbola:

```
M = e sinh H - H       (e > 1)
```

Both are solved with a **safeguarded Newton iteration**: the root is bracketed first, every Newton step that would leave the bracket is replaced by a bisection step, and the bracket is narrowed as the iteration goes. That gives quadratic convergence near the root without the classic failure mode of plain Newton, which diverges at high eccentricity when started at `E = M`.

The elliptic bracket is `[M - e, M + e]`, which is valid at every eccentricity because `|sin E| <= 1`.

## API

| Function | What it returns |
|---|---|
| `solveElliptic(M, e, tol, maxIter, status)` | `Solution` with `E`, `residual`, `iterations`, `converged` and the full iteration `log` |
| `solveHyperbolic(M, e, tol, maxIter, status)` | the same for the hyperbolic anomaly `H` |
| `solveKepler(M, e)` | just `E`; the original one-line interface, throws on bad input |
| `radius(a, e, E)` | `r = a (1 - e cos E)` |
| `trueAnomaly(e, E)` | true anomaly `nu` from the eccentric anomaly |
| `orbitalPeriod(a, mu)` | `T = 2 pi sqrt(a^3 / mu)` |
| `meanMotion(a, mu)` | `n = sqrt(mu / a^3)` |
| `meanAnomalyAtTime(t, M0, a, mu)` | `M = M0 + n t` |
| `visViva(r, a, mu)` | `v^2 = mu (2/r - 1/a)` |
| `position(a, e, E)` / `velocity(a, e, E, mu)` | `Vec2` position and velocity, focus at the origin, periapsis on +x |

Errors are reported through `Status` (`BadEccentricity`, `BadTolerance`, `BadIterationLimit`, `NotConverged`) instead of exceptions, so the library is usable where exceptions are not. `solveKepler` keeps the old throwing behaviour for code written against the first version.

Units are whatever you use consistently: radians for angles, and `mu` in the matching units (for Earth, `mu = 3.986004418e14 m^3/s^2` with `a` and `r` in metres).

## Build and run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
./build/kepler-cli --e 0.5 --M 1.0 --a 1.0 --mu 1.0
```

```
Kepler's equation: M = E - e sin E
  e = 0.500000, M = 1.000000 rad, a = 1.000000, mu = 1
  iter                    E     residual         step
     1         0.750000000000     -7.182e-01    2.500e-01
     ...
     7         1.498701133518      1.643e-14    1.710e-14
  E        = 1.498701133517865 rad
  residual = 1.643e-14 after 7 iterations (converged)
  r        = 0.963983622781
  true anomaly = 2.030806214849 rad (116.356625 deg)
  speed    = 1.036688981222
  period   = 6.283185307180
  position = (-0.427967245561, 0.863775701045)
```

`--json` prints the same result as one JSON object, and `--sweep --samples N --json` samples one full orbit at `e = 0.1, 0.5, 0.9`, which is exactly what the demo page plots.

## Tests

```bash
ctest --test-dir build --output-on-failure
```

3709 checks in 15 groups, all passing: the known eccentric anomaly for `e = 0.5, M = 1` to 1e-12 with the residual checked independently; the circular case `E = M`; high eccentricity up to 0.9999 at six mean anomalies each; angle reduction for `M`, `M + 2pi` and `M - 4pi`; a residual that never grows step to step; periapsis and apoapsis radii; the period of the `a = 1, mu = 4pi^2` one-year orbit; vis-viva against the velocity vector at five anomalies; velocity checked as the numerical derivative of position; the hyperbolic case including its odd symmetry; every error path; the iteration limit being reported rather than hidden; no NaN anywhere in 200 solves; and a 360-point sweep at `e = 0.99` that must converge everywhere in at most 20 iterations.

## CI

`.github/workflows/ci.yml` builds with GCC and Clang, treats warnings as errors (`-Werror`), runs the tests through CTest, then runs the CLI: one JSON solve checked against the known value, and a full sweep whose JSON is validated for point counts, iteration counts and periapsis/apoapsis agreement.

## Regenerating the demo data

```bash
cmake -S . -B build && cmake --build build
python3 tools/gen_demo.py --index index.html
```

The script runs `kepler-cli --sweep --json`, checks the result, and writes both `demo_data.json` and the data block inside `index.html`. No number on the page is typed by hand.

## History

The first version of this repository was a single `kepler.cpp` with one Newton loop and a `test.cpp`. It has been replaced by the header/implementation split in `include/` and `src/`, with the original `solveKepler` and `radius` functions kept under the same names so the old interface still compiles.

## Licence

MIT. See [LICENSE](LICENSE).
