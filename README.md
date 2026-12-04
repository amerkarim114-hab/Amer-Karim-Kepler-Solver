# Amer Karim Kepler Solver (C++)
Solves Kepler's equation M = E - e sin E (Newton) and gives orbital radius r = a(1 - e cos E). Gravitation/orbits for Thanawiya physics and engineering.
`g++ -o kepler kepler.cpp && ./kepler 1.0 0.5 1.0` -> E=1.4987011335 r=0.963984. Tests: `g++ -o t test.cpp && ./t` (2000 random orbits). By Amer Karim.
