# Coarse zeros and the boundary of a ball

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem.

DOI: [10.5281/zenodo.25181554](https://doi.org/10.5281/zenodo.25181554)

Paper: [Coarse_Zeros_and_the_Boundary.pdf](Coarse_Zeros_and_the_Boundary.pdf) (source: [Coarse_Zeros_and_the_Boundary.tex](Coarse_Zeros_and_the_Boundary.tex)).

## Abstract

For a holomorphic map of C^n to itself, count the connected components of the set where its norm is at most delta in a ball that contain a zero of the map. Buhovsky, Polterovich, Polterovich, Shelukhin and Stojisavljevic bounded this number by a constant times L^(2n-1), where L = log(max of the map on a ball of radius ar, divided by delta), for fixed a > 1 and L > log 2. They asked whether the exponent could be reduced to n. We give a negative answer for every n >= 3. In dimension three the count can be at least c L^(7/2), even for a single entire map of order zero with simple zeros and fixed delta. On the other hand, in dimensions two and three the average of the count over radii between 0 and r is O(L^n), and this is sharp. In all dimensions the same bound holds at the prescribed radius for components containing a zero at distance at least r/L from the sphere.

## Contents

- `Coarse_Zeros_and_the_Boundary.tex`, `.pdf`: the paper. Build with `tectonic Coarse_Zeros_and_the_Boundary.tex`.
- `code/bounds_check.py`, `code/Exponents.csv`, `code/checks.txt`: checks of the exponents in the table of bounds, congruences in selected examples and signs at sample points of the three-dimensional construction. The proofs do not depend on the code.
