#define TESTING
#include "kepler.cpp"
#include <cassert>
int main() {
  assert(std::fabs(solveKepler(0, 0.5)) < 1e-12);
  assert(std::fabs(solveKepler(M_PI, 0.9) - M_PI) < 1e-12);
  assert(std::fabs(solveKepler(1.0, 0.0) - 1.0) < 1e-12);
  srand(9);
  for (int i = 0; i < 2000; i++) { double e = (rand() % 990) / 1000.0, M = (rand() % 6283) / 1000.0, E = solveKepler(M, e);
    assert(std::fabs(E - e * std::sin(E) - M) < 1e-10);
    double r = radius(1.0, e, E); assert(r >= 1 - e - 1e-12 && r <= 1 + e + 1e-12); }
  try { solveKepler(1, 1.0); assert(false); } catch (std::invalid_argument&) {}
  std::puts("kepler tests passed");
}
