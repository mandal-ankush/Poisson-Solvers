# Poisson solvers

[![tests](https://github.com/mandal-ankush/Poisson-Solvers/actions/workflows/test.yml/badge.svg)](https://github.com/mandal-ankush/Poisson-Solvers/actions/workflows/test.yml)

Two parallel solvers for the Poisson equation

    ∇²Φ = 4πρ

on uniform 3D Cartesian grids, written in C with MPI:

| Folder | Method |
|---|---|
| `RKL` | Runge–Kutta–Legendre (RKL) relaxation on a single grid |
| `Multigrid` | V-cycle multigrid with Gauss–Seidel, SOR, RKL or Jacobi smoothing |

They are the Cartesian solvers of the self-gravity module for the PLUTO code
([Mandal, Mukherjee & Mignone 2023, ApJS, 268, 40](https://doi.org/10.3847/1538-4365/aced0a)),
extracted to run on their own. Each folder is self-contained.

## Usage

```bash
cd RKL                        # or Multigrid
make                          # parallel version; make PARALLEL=FALSE for serial
mpirun -np 4 ./poisson_rkl    # or ./poisson_mg
```

Three files define a problem:

| File | Content |
|---|---|
| `init.c` | `Init()` assigns the density; `AnalyticPotential()` optionally gives the exact solution |
| `poisson.ini` | domain and number of cells |
| `definitions.h` | boundary conditions, solver options and tolerance |

To use another test problem, copy its files from `Test_Problems/` and run `make` again.
The density and the potential are written to `rho.dbl` and `phi.dbl`:

```python
phi = np.fromfile("phi.dbl").reshape(n3, n2, n1)
```

### Options in `definitions.h`

| Option | Values |
|---|---|
| `GRAV_BOUNDARY` | `GRAV_ISOLATED` (multipole expansion up to `MP_LMAX`), `GRAV_PERIODIC` |
| `POISSON_EPS` | tolerance: largest relative change of the potential in one iteration |
| `S_TYPE` | number of RKL stages: `ACC` (increasing) or `STAT` (constant) |
| `MG_SMOOTHER`, `MG_KERNEL` | `MG_GS`, `MG_SOR`, `MG_RKL`, `MG_JACOBI`: smoother, and solver of the coarsest level |

The RKL solver works with any number of cells and processors. The multigrid solver needs a
number of processors that is a power of 2; the number of cells should be a power of 2 too.

## Tests

`python3 tests/run_tests.py` (needs numpy) checks second-order convergence against analytic
potentials, the residual of the discrete equation, and the agreement between runs on
different numbers of processors.

## Performance

Gaussian sphere, 128³ cells, tolerance 10⁻⁸, on a laptop (Intel Core Ultra 7 258V, 8 cores
of two different types); time in seconds, best of two runs:

| Processors | RKL | Multigrid (GS + RKL) |
|---|---|---|
| 1 | 6.26 | 1.56 |
| 2 | 3.63 | 0.82 |
| 4 | 2.98 | 0.68 |
| 8 | 2.54 | 0.38 |

At the same tolerance the final residuals differ: 5×10⁻¹⁰ for RKL and about 4×10⁻⁸ for
multigrid, relative to the source.

## License

GNU General Public License, see `COPYING`. `arrays.c` and parts of the header files are taken
from the PLUTO code by A. Mignone (http://plutocode.ph.unito.it), which has the same license.
