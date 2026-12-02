# velocech benchmark — Čech persistent homology against methods from the literature

This folder contains the experiments comparing **velocech**, our code for the Čech $H_1$
barcode of a point cloud, with methods from the literature:

* **alphadual** — the alpha filtration by dual active-set quadratic programming of
  E. Carlsson & J. Carlsson, *Computing the alpha complex using dual active set quadratic
  programming* (arXiv:2310.00536). The authors' implementation is in MAPLE; for a fair
  comparison with compiled code we implemented their Algorithm 1 ourselves, in C++
  (`alphadual.cpp`). Before using it in the comparison, we checked that our implementation is
  correct and that it reproduces the results of the original paper (see
  [Our alphadual implementation and its sanity checks](#our-alphadual-implementation-and-its-sanity-checks)).
* **GUDHI alpha** — the alpha complex of GUDHI (`Gudhi::alpha_complex`, built on CGAL's
  Delaunay triangulation in any dimension).
* **GUDHI Čech** — the Čech complex of GUDHI (`Gudhi::cech_complex`).

All codes run on the same point clouds, each run under a time limit, with the
running time and the peak memory recorded for every run. 
Results are collected in Excel files and turned into the LaTeX tables of the paper.

---

## What is compared

| In the scripts | In the tables | Program | Computes | Time reported (`time_s`) |
|---|---|---|---|---|
| `velocech` | `\velocech` | `velocech/H1_skip.cpp` | the complete Čech $H_1$ barcode (bars on a diameter scale, i.e. 2 × radius) | its own "Time for distances" + "Time after computing distances" |
| `gudhi` | `\gudhia` | `gudhi_alpha/gudhi_alpha.cpp` | GUDHI's alpha filtration up to `r_max` (the paper: `inf`) and the maximum dimension | computation, reading excluded |
| `gudhi_cech` | `\gudhic` | `gudhi_cech/gudhi_cech.cpp` | GUDHI's Čech filtration up to a finite radius (the paper: `half-diameter`) and the maximum dimension | computation (incl. the diameter), reading excluded |
| `half_diameter` | `\alphadual` | `alphadual.cpp` (via `alpha_at_half_diameter.py`) | the alpha filtration of Carlsson & Carlsson up to $r = D/2$ ($D$ = diameter) | diameter + alpha construction, reading excluded |
| `alphadual` | — | `alphadual.cpp` | the same algorithm up to a given `r_max` | computation, reading excluded |

The maximum simplex dimension of the filtrations is 2 by default (`--max-dim`).

---

## Running the experiments

### 1. Setup (once)
* **Python 3** with the packages: `python -m pip install -r requirements.txt`.
  (Windows + Anaconda in Git Bash: run `conda init bash` once in the Anaconda Prompt, then reopen   Git Bash, so that `python` is found.)
* **A C++ compiler: g++.** On Windows, MSYS2 (UCRT64). GUDHI alpha and GUDHI Čech also need CGAL, Eigen, Boost, GMP and MPFR; in the **MSYS2 UCRT64** terminal:
  ```bash
  pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cgal mingw-w64-ucrt-x86_64-eigen3 \
            mingw-w64-ucrt-x86_64-boost mingw-w64-ucrt-x86_64-gmp mingw-w64-ucrt-x86_64-mpfr
  ```
  (Linux: `sudo apt install g++ libcgal-dev libeigen3-dev libboost-dev libgmp-dev libmpfr-dev`.)
* **Nothing needs to be compiled by hand.** The experiment scripts build all four programs
  (velocech, alphadual, GUDHI alpha, GUDHI Čech) from source on the machine they run on, with
  g++ — found on the PATH or in the usual MinGW/MSYS2 folders (else set
  `MINGW_BIN=/c/path/to/mingw64/bin`) — statically linked on Windows, and test that each one
  starts. velocech and the GUDHI programs are rebuilt when their source changes, alphadual when
  it is missing or older than version 1.2.

### 2. Generate the point clouds
```bash
python make_inputs.py inputs/2sphere_noise005      # once per shape / noise level
python make_inputs.py inputs/torus_noise005
```
It asks for the tadasets shape and its parameters (noise, sphere dimension, ...), the numbers of
points, the ambient dimensions and the number of samples (the paper: 5); other questions only
matter for alphadual's own benchmark (press Enter). It writes `points/`, with one CSV file per
point cloud — `<shape>_<points>_<ambient dim>_<sample>.csv`, e.g. `2sphere_1000_5_1.csv`, one
point per line, coordinates with 17 significant digits (read back exactly) — and `index.csv`
describing every file (shape, parameters, size, dimension, seed). Keep different noise levels in
different folders.

### 3. Run
```bash
bash run_batches.sh                      # several experiments in a row, unattended
bash run_all_experiments.sh              # one experiment, interactive
```
* **`run_all_experiments.sh`** asks for the folder containing the input subfolders (each
  subfolder, or its `points/`, holds point clouds), the time limit per run, the algorithms, and
  the parameters they use: `r_max` and maximum dimension, the alphadual QP solver (`daqp`: the
  active-set method the paper's authors use, or `native`: our own), GUDHI's precision, the radius of GUDHI Čech (`--cech-r`, a number
  or `half-diameter`), the number of threads of velocech. Every algorithm runs on every input,
  subfolder by subfolder, in increasing number of points.
* **`run_batches.sh`** first asks how many batches and the settings of each (e.g. velocech on one
  folder, GUDHI Čech on another), checks each batch at once (settings, programs built and started,
  input folder), then runs them one after the other; a failing batch does not stop the others; on
  Windows the computer is kept awake meanwhile. After an interruption:
  `bash run_batches.sh --resume batches_<date>`.
* Both are crash-safe: results are saved after every run; `run_all_experiments.sh --out <results>
  --resume` continues an interrupted experiment without repeating finished runs.
* **Skipping larger inputs:** when an algorithm reaches the time limit or fails (e.g. out of
  memory) on an input, it skips the larger inputs of the same kind — same shape, same parameters
  (noise, ...), same ambient dimension; other kinds still run (`--skip-larger
  failure|timeout|never`).

Main options of `run_all_experiments.sh` (all asked when missing): `--inputs DIR`,
`--time-limit S`, `--algorithms velocech,gudhi,gudhi_cech,half_diameter`, `--r R`,
`--max-dim D`, `--solver daqp|native`, `--precision fast|safe|exact`, `--cech-r R`,
`--velocech-threads N`, `--skip-larger MODE`, `--out DIR`, `--resume`, `--check-only`.

### 4. Results and tables
Each input subfolder gets `summary_<subfolder>_<start date>_<time>.xlsx` (distinct names, so that
several can be open in Excel) with the sheets *Settings* (all settings, program versions,
compilers and flags, platform), *Runs* (one row per input and algorithm), *Summary* (per
algorithm), *Time by input* and *Memory by input*.

The LaTeX tables of the paper (SoCG / LIPIcs style) are generated from these files:
```bash
python spheres_to_latex.py <folder with the summary .xlsx files>              # n-sphere tables
python spheres_to_latex.py <folder> --only torus -o torus_tables.tex          # torus tables
```
`spheres_to_latex.py` writes one table with every n-sphere in its own dimension n+1
(`tab:time-dspheres`), then one table per n-sphere over all its ambient dimensions
(`tab:time-<n>sphere`), and the same tables for the peak memory (`tab:mem-...`). Rows:
`\velocech`, `\gudhia`, `\gudhic`, `\alphadual`; values are means over the samples; `10m+` =
time limit reached, `OOM` = out of memory ($^\dagger$: by some of the samples only), `--` = not
run because a smaller input of the same kind reached a limit; best value of each column in bold.
Each table environment can be copied separately into the paper, which needs `booktabs`,
`multirow` (loaded by LIPIcs) and its own definitions of the four macros; the font size of each
table is chosen so that it fits the LIPIcs text width.

---

## How the runs are measured

* **Time (`time_s`)**: each program's own measurement of its computation, with **reading the
  input excluded** (see the table above). The input files are prepared before any run and never
  timed (velocech's text format, alphadual's binary format).
* **Peak memory**: measured from outside each program by `measure_run.py`, which only waits for
  the program (nothing runs inside or alongside it): on Windows the peak committed memory of the
  program (Windows job object), on Linux the peak resident memory. alphadual (version ≥ 1.2)
  reports its own peak memory, which is used for the `half_diameter` runs — measured from outside,
  those runs would show the Python process that computes the diameter (on Windows NumPy/SciPy alone
  commit about 1.5 GB).
* **Wall time** (from outside, including start-up and reading) is also recorded.
* **Status** of every run: `ok`, `timeout` (stopped at the time limit), `error` (with the reason,
  e.g. `std::bad_alloc` = out of memory, shown as `OOM` in the tables) or `skipped`.

---

## Folder contents

**The experiments**

| | |
|---|---|
| `run_batches.sh` | several experiments in a row, unattended (`--resume`) |
| `run_all_experiments.sh` | one experiment: all chosen algorithms on all inputs; builds the programs |
| `measure_run.py` | runs one program with the time limit; wall time and peak memory from outside |
| `experiments_to_excel.py` | the Excel summary of each input subfolder |
| `make_inputs.py` | generates the point clouds (tadasets) |
| `results_to_latex.py` | an earlier table layout (one table per input type); also used by `spheres_to_latex.py` |

**The compared programs**

| | |
|---|---|
| `velocech/` | the velocech repository (github.com/bjerkevik/EfficientCips), used unchanged; put its current version here |
| `velocech_build/` | builds velocech when g++ is not available (CMake fallback) |
| `alphadual.cpp`, `third_party/` (DAQP, nanoflann), `Makefile`, `CMakeLists.txt` | alphadual |
| `alpha_at_half_diameter.py` | alphadual at $r = D/2$: exact diameter, then alphadual |
| `gudhi_alpha/` | GUDHI alpha (C++, GUDHI headers included; see its README) |
| `gudhi_cech/` | GUDHI Čech (C++, GUDHI headers included; see its README) |

**Sanity checks of our alphadual implementation** (see the section of that name):

| | |
|---|---|
| `validate_against_gudhi.py` | our implementation (Python, or C++ with `--cpp`) against GUDHI's alpha complex |
| `compare_cpp_python.py` | the C++ program against the Python implementation |
| `reproduce_paper_section4.py`, `data/` | re-runs the experiments of Carlsson & Carlsson's Section 4 on their data sets |
| `alpha_dualqp.py` | our first implementation (Python/Numba), used as the reference |
| `run_benchmark.sh`, `make_inputs.py`, `collect_results.py`, `alphadual_io.py`, `run_experiments.py`, `summary_to_latex.py` | alphadual's own benchmark (timings on tadasets clouds, Excel, LaTeX) |

---

## The compared programs in detail

### velocech
* Source: `velocech/H1_skip.cpp` (another program of the repository with
  `VELOCECH_SOURCE=H1_for_testing.cpp`). Compiled with `g++ -O3 -fopenmp -std=c++17` (statically
  on Windows), the compiler's runtime DLLs are also copied next to it, and a start-up test runs
  before the experiments. `VELOCECH_EXE=/path/to/program` uses an existing build instead.
* Its distance step is multi-threaded (OpenMP): `--velocech-threads N` (default: all cores;
  `1` = single-threaded like the other codes). The choice is recorded in the settings.
* It reads text files whose first line is the ambient dimension; the experiment scripts write
  every input in that form (same numbers) before the runs. Point indices are 16-bit: at most
  65,536 points.
* Reported per run: `time_s`, `distance_time_s`, `h1_time_s`, `n_h1_bars`, skipped / reduced
  cofaces.

### alphadual (Carlsson & Carlsson, arXiv:2310.00536)
* Our C++ implementation of their Algorithm 1 (`alphadual.cpp`): Čech graph (nanoflann KD-tree or
  brute force), one dual QP per candidate simplex — solved with DAQP v0.10.3, the C
  implementation of the dual active-set method of Arnström, Bemporad and Axehill that the authors
  use (in a MAPLE version), or with our own active-set solver — candidates of dimension k from the accepted simplices of dimension k−1,
  output in filtration order. Any maximum dimension.
* In the comparison it runs at $r = D/2$ (`half_diameter`), the diameter $D$ being computed
  exactly beforehand and included in the time.
* Built with `-O3 -march=native` (the Makefile's flags).

### GUDHI alpha and GUDHI Čech
* GUDHI 3.11.0 (headers included, MIT license) with the CGAL of the compiler's installation.
* `--precision fast|safe|exact` (GUDHI's modes; default `safe`). On points of a low-dimensional
  manifold embedded in a higher dimension, `fast` gave a wrong alpha complex in a check (more
  simplices than the exact one), while `safe` and `exact` were correct.
* GUDHI alpha builds the full Delaunay triangulation whatever `r_max` and the maximum dimension,
  so its cost grows very fast with the ambient dimension. GUDHI Čech needs a finite radius and is
  built only up to the maximum dimension; its memory per simplex grows with the ambient dimension
  (about 9 KB in dimension 50 with `safe`), hence the `OOM` results.
* Filtration values are written as squared radii, as alphadual's.

---

## Correctness checks

* **velocech**: on a generic 400-point 2-sphere, its 573 $H_1$ bars are exactly twice GUDHI's
  alpha $H_1$ bars (difference ≤ 3·10⁻¹⁶), as expected (Čech = alpha persistence; diameter scale).
* **alphadual** (our implementation): checked against GUDHI and against the results of the
  original paper — see the next section.
* **GUDHI Čech** (our program): same simplices and values as a brute-force Čech computation, and
  the same $H_1$ bars as the alpha filtration, in $\mathbb{R}^3$ and the same cloud in
  $\mathbb{R}^5$.

---

## Points to state when reporting the comparison

* velocech computes the $H_1$ barcode (persistence included); the other codes build filtrations
  (no persistence computed).
* velocech is multi-threaded unless run with one thread; the other codes are single-threaded.
* Compiler flags: alphadual `-O3 -march=native`; velocech, GUDHI alpha and GUDHI Čech `-O3`.
  All of them, with versions and platform, are recorded in the Settings sheet of every summary.
* GUDHI's precision mode used (see above).
* alphadual memory values are its own only from version 1.2 on (the Settings sheet records the
  version).

---

## Our alphadual implementation and its sanity checks

Carlsson & Carlsson published their algorithm with a MAPLE implementation. To compare it with
velocech and GUDHI on equal terms (compiled code, same inputs, same measurements), we
implemented their Algorithm 1 ourselves: first in Python/Numba (`alpha_dualqp.py`), then in C++
(`alphadual.cpp`, the version used in the comparison). Since the comparison relies on this
implementation, we made sure that it is **correct** and **faithful to the original**:

1. **Correct: same result as GUDHI.** On 35 test cases — tadasets shapes and uniform random
   points in dimension 2–4, simplex dimensions 0 to 5, weighted points, complete filtrations,
   both QP solvers (only DAQP for complete filtrations) — our implementation gives exactly the same simplices and the same filtration
   values (squared radii) as GUDHI's alpha complex, in a valid filtration order and without any
   failed QP. Both the Python and the C++ versions pass all 35 cases.
   ```bash
   python validate_against_gudhi.py          # Python implementation
   python validate_against_gudhi.py --cpp    # C++ program
   ```
2. **C++ = Python.** On the paper's data sets and on point clouds in high dimension (where GUDHI
   cannot be used as a reference), for simplex dimensions 0 to 4, the C++ program gives the same
   filtrations as the Python implementation (`python compare_cpp_python.py`).
3. **Reproduction of the original paper (Section 4).** `reproduce_paper_section4.py` re-runs the
   paper's experiments on the paper's data sets (in `data/`), with the C++ program up to
   tetrahedra:
   ```bash
   python reproduce_paper_section4.py --cpp --max-dim 3 [--betti]
   ```

   | Paper's experiment | Paper: vertices / edges / triangles / tetrahedra | Ours |
   |---|---|---|
   | 4.1 Stanford bunny, 5000 points | 5000 / 23830 / 29995 / 11163 | **identical** (also the max. Čech degree, 200) |
   | 4.3 cyclooctane, 6040 points in $\mathbb{R}^{24}$, $r=0.25$ | 6040 / 24646 / 28352 / 11858 | **identical** |
   | 4.3 optical image patches, 1000 points, $r=0.5$ | 1000 / 44080 / 454843 / – | 1000 / 44081 / 454861 with DAQP (+1 edge, +18 triangles: < 0.005 %) |
   | 4.2 cube $[-1,1]^{10}$, 1000 random points, $r=1$ | 1000 / 64785 / 560459 / 1783194 | random data: means over 5 samples within 1.4 standard deviations of the paper's counts |

   * The bunny is reproduced with $r = 0.01$: the paper describes its radius as "approximately
     1/15 of the diameter", which matches the largest side of its bounding box (≈ 0.155, and
     0.155/15 ≈ 0.01) rather than its actual diameter (0.198); $r = 0.01$ gives exactly the
     paper's counts.
   * Optical patches: the few extra simplices have extremely thin Voronoi faces (≈10⁻⁶ in squared
     distance), below the precision of the data file (about 5 significant digits); an exact LP
     confirms that they are genuine. The topology is the same: Betti numbers (1, 1), as in the
     paper; the cyclooctane's $b_0, b_1$ also agree with the paper.
   * The paper's running times were measured in MAPLE and are not comparable with compiled code,
     which is why the comparison with velocech uses our C++ implementation.

**alphadual's own benchmark** (timings of alphadual alone on tadasets point clouds; used while
developing the implementation):
```bash
./run_benchmark.sh                                  # C++ program → Excel (crash-safe, --resume)
python run_experiments.py                           # the same with the Python implementation
python summary_to_latex.py <excel file>             # its Summary sheet → LaTeX
python alpha_at_half_diameter.py <folder or files>  # alphadual at r = D/2 on given point clouds
```
`make` (or `cmake -S . -B build-cmake && cmake --build build-cmake --config Release`) builds
alphadual by hand; `./alphadual --version` shows its version, solver libraries and flags.

---

## Windows notes

* Run the scripts from an open Git Bash window, with `bash script.sh` (not by double-clicking).
* Unzip packages *into* the folder: Windows' "Extract All" adds a folder named after the zip
  (the scripts still find `gudhi_alpha/`, `gudhi_cech/` and `velocech/` one level deeper).
* On any error the scripts stop with a box giving the step and the reason, also saved in
  `run_all_last_error.txt`; the log of every experiment is `run_all.log` in its results folder.
* Close Excel files before a run ends, or the latest results go to `..._latest.xlsx`.

## Third-party code
DAQP v0.10.3 (MIT) and nanoflann 1.14.0 (BSD) in `third_party/`; GUDHI 3.11.0 headers (MIT) in
`gudhi_alpha/third_party/` and `gudhi_cech/third_party/`; licenses next to them. velocech
(`velocech/`) is the repository https://anonymous.4open.science/r/Velocech-B636/
