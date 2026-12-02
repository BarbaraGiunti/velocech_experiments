# gudhi_cech — Čech filtration with GUDHI (any ambient dimension)

`gudhi_cech` computes the Čech filtration of a point cloud up to a radius `r` and a maximum
dimension `d` with GUDHI's `Gudhi::cech_complex::Cech_complex` (proximity graph, then expansion
keeping the simplices whose minimal enclosing ball has radius ≤ r). Same options, file formats
and timing protocol as `gudhi_alpha` and `alphadual`; filtration values are written as
**squared radii**, like theirs (GUDHI stores radii; they are squared on output).

* The radius must be **finite** (with r = ∞ every subset of points is a simplex), or
  `half-diameter`; the complex is built only up to `--max-dim`.
* The Čech complex contains the alpha complex: many more simplices, the same persistence.
  Checked: identical simplices and values to a brute-force Čech computation, and identical H1
  bars to the alpha filtration, in R³ and for the same cloud embedded in R⁵.
* Unlike the alpha complex it builds no Delaunay triangulation, so points on a low-dimensional
  manifold embedded in a high ambient dimension are no problem.

## Build
**Automatic:** `run_all_experiments.sh` builds it (algorithm `gudhi_cech`) with `g++`, exactly
like `gudhi_alpha` (see `gudhi_alpha/README.md`; the same MSYS2 packages: CGAL, Eigen, Boost,
GMP, MPFR). The GUDHI headers are shipped in `third_party/gudhi` (GUDHI 3.11.0, MIT license).
**By hand:** `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --config Release`.

## Use
```bash
./gudhi_cech INPUT OUTPUT.alpha --r 0.4 --max-dim 2 [--precision fast|safe|exact]
```
In `run_all_experiments.sh` it uses `--r` (or `--cech-r R`; asked when `--r` is `inf`).
