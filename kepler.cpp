// Amer Karim Kepler Solver (C++): solves Kepler's equation M = E - e sin E and gives orbital radius.
#include <cmath>
#include <stdexcept>
#include <cstdio>
#include <cstdlib>
double solveKepler(double M, double e) {
  if (e < 0 || e >= 1) throw std::invalid_argument("0 <= e < 1");
  M = std::fmod(M, 2 * M_PI); if (M < 0) M += 2 * M_PI;
  double E = e < 0.8 ? M : M_PI;
  for (int i = 0; i < 100; i++) { double d = (E - e * std::sin(E) - M) / (1 - e * std::cos(E)); E -= d; if (std::fabs(d) < 1e-14) break; }
  return E;
}
double radius(double a, double e, double E) { return a * (1 - e * std::cos(E)); }
#ifndef TESTING
int main(int c, char** v) {
  if (c < 4) { std::puts("usage: kepler M(rad) e a"); return 1; }
  double M = std::atof(v[1]), e = std::atof(v[2]), a = std::atof(v[3]);
  double E = solveKepler(M, e); std::printf("E=%.10f r=%.6f\n", E, radius(a, e, E)); }
#endif
