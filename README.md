# MFWH Toolbox

Multi-frequency WaveHoltz (MFWH) with a core that does not depend on the geometry, plus one discretization class per case
(1D boundary conditions, then 2D geometries, then a GUI).

## Folders
| folder | what is in it |
|---|---|
| `core/` | geometry-independent MFWH: filters, time grid, mu / convergence rate, wave solve, FPI, GMRES, deflation, Helmholtz |
| `disc/` | one `classdef` per discretization (`Discretization.m` = the interface, `Interval1D.m`, ...) |
| `tests/` | manufactured-solution tests and regression tests against the old codes |
| `notes/` | one LaTeX note per case (math first, checked before any code); `notes/tex/` = the macros |
| `baselines/` | outputs of the old codes, used for the regression tests (do not edit) |
| `logs/experiments.txt` | log of every experiment: purpose, what was run, results, notes |
| `scratch/` | experiments (not in git) |
| `gui/` | later |

The old codes are references only and are never edited:
`Fall2026/1D WaveHoltz Algorithm`, `Fall2026/2D WaveHoltz Algorithm`, `Summer 2025/1D WaveHoltz`.

## Status
| step | case | status |
|---|---|---|
| A0 | folder, git, baselines of the old 1D code | done (2026-11-04) |
| A1 | core + `Interval1D` Dirichlet, 2nd order | |
| A2 | Neumann | |
| A3 | periodic | |
| A4 | mixed D/N | |
| A5 | 4th order (all BCs) | |
| A6 | `runMFWH(disc,cfg)` driver | |
| B  | 2D: rectangle, all BCs, annulus | |
| C  | GUI | |
