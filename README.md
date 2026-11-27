# DGFEM

Fortran research solvers for discontinuous Galerkin (DG) and local discontinuous Galerkin (LDG) discretizations. The collection follows the progression from one-dimensional Burgers problems to two-dimensional transport on unstructured triangles. The `pre-refactor` tag identifies the original programs and study outputs.

## Reproduce an example

Install GNU Fortran, Bash and Python 3.8 or newer. Run these commands from this repository.

```sh
./run_case.sh cases/convecdiff_ldg.cfg
./run_case.sh cases/viscous1d.cfg elements=50 steps=20
python3 tests/check_cases.py
```

The first example evolves a manufactured convection–diffusion solution for ten steps on the supplied 1,250-triangle mesh. Open the last VTK file in the printed run directory and inspect `txt_out/L2_error.dat` for the initial and final errors. The regression command also builds and executes the other four solver entries. It checks time-step refinement at fixed spatial resolution, and compares each 1D final error with its history. To compile without running, use `./build.sh all` or `./build.sh viscous1d`. Executables go in `build/`. Set `FC`, `FFLAGS`, `LDFLAGS` or, on macOS, `SDKROOT` as needed.

| Case in `cases/` | Discretization and output |
| --- | --- |
| `linear_dg.cfg` | 2D linear transport, discontinuous field and polynomial-degree map |
| `burg_ldg.cfg` | 2D viscous Burgers, LDG auxiliary gradient and numerical flux |
| `convecdiff_ldg.cfg` | 2D convection–diffusion with a time-dependent exact solution, source term and spatial L2 error |
| `burgers1d.cfg` | 1D inviscid Burgers with a short pre-shock example. Its characteristic reference solution is intended for the smooth regime. |
| `viscous1d.cfg` | 1D viscous Burgers on an interval with zero boundary values and a sine half-wave. The error history and final norms use a Cole–Hopf reference. |

## Configure a run

Each case file contains one `key=value` per line. Each command-line assignment overrides that key. Relative paths are resolved from the case file, including paths supplied as overrides. Use `output_root=/path/to/results` to change the parent of the unique run directory.

| Setting | Meaning |
| --- | --- |
| `steps`, `dt` | Number of updates from the initial condition at time zero, and positive step size |
| `p_initial`, `p_max`, `d_param` | Initial and maximum local polynomial order and positive adaptivity factor. Orders range from 0 to 3 in 2D and 0 to 5 in 1D. |
| `mesh`, `basis` | Gmsh 2 ASCII triangular mesh and Gram–Schmidt coefficient file for a 2D run |
| `output_stride`, `debug_output` | 2D snapshot interval and optional diagnostics (0 or 1). Initial and final states are always written. |
| `kappa` | Diffusivity for the 2D LDG cases |
| `x_left`, `x_right`, `elements` | Interval endpoints and number of 1D elements |
| `reynolds` | Positive Reynolds number for the 1D viscous problem |

Each invocation builds and runs one solver. The shell creates its workspace through `scripts/prepare_case.py`. This helper validates case keys and translates them into the original positional Fortran input format. The directory contains `effective.cfg`, copied inputs, the executable, `command.log` (invocation, compiler and Git state when available), `run.log` and `exit-code`. Replay a run with `./run_case.sh /path/to/run/effective.cfg`. For a mesh study, `./study_1d.sh` runs the viscous case at 100 and 500 elements in separate directories. Both examples use Reynolds number 500, a time step of 0.000002 and 20 updates, so the final errors refer to the same physical time. The test checks that refinement reduces the final L2 error.

## Source layout

The 2D drivers and their physical fluxes live in `linear_dg/`, `burg_ldg/` and `convecdiff_ldg/`. Shared triangle geometry, neighbor lookup, basis evaluation, integration rules and solver settings live in `common/`. The 1D drivers and historical Gnuplot studies are under `test_1d/`. The original file lists, mesh examples and standalone sources for generating basis data remain in their case directories. Existing two-dimensional input records may omit the final snapshot interval and debug flag. The 1D drivers accept the element count after the original records, or via `--nelm N`.

The Dunavant integration implementation is by John Burkardt and carries the GNU LGPL notice in [common/dunavant.f90](common/dunavant.f90). The original reference and author information are preserved in that source.
