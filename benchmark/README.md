# Benchmarks and examples

`make build` builds this folder with the kernel; `make test` runs its checks. Each script runs with no
arguments in seconds; `--help` lists the options. Python needs NumPy and SciPy.

`python3 run.py [ci|nightly|validate]` runs all benchmarks from one table of commands and limits, and prints N,
times, and the value nearest to its limit (`reports/suite.md`). `make gates` = what CI runs; `make validate`: more
meshes and degrees; `nightly` needs gmsh.

`--report [PDF]` (layered, junction, junction_plots, octants, icosphere, PIFA, patch, Yagi): PDF report with geometry, mesh, results, run times,
machine and commit; default `reports/<script>_<date>_<commit>.pdf`. Needs matplotlib and LaTeX.
`--max KEY=LIMIT` (icosphere, layered, junction, octants, PIFA, patch, Yagi; repeatable): exit 1 if a run is above the limit, NaN, or has no value; `--json FILE` holds the keys.
`--threads N`: default 0 (`OMP_NUM_THREADS` if set, else all cores); `icosphere.py` alone 1 (time per pair of one core).
`--phase DEG`: surface current in the report at the time wt = DEG (default 0).

| folder | content | first command |
|---|---|---|
| `examples/` | tutorial: plate RCS in C, C++, Fortran, Python, Octave | `python3 examples/plate.py` |
| `sphere/` | layered sphere (any layers, lossy media, PEC/PMC/IBC core, GIBC sheets, dipoles) against its exact series; wizard window; specs `coated.json`, `ibc.json`, `gibc.json`; PEC icosphere reference; `octants.py`: sphere cut into 8 regions (multi-region junctions); `junction.py`: coated sphere cut at z = 0, PEC or IBC core at junction edges, against the series; `junction_plots.py OUT`: PMCHWT, PS, CPS on that sphere, figures | `python3 sphere/wizard.py` (needs tkinter, matplotlib) or `python3 sphere/layered.py` (`--mesh m.png`: mesh view; `--mesher gmsh --n 10`: gmsh mesh) |
| `pifa/` | conformal PIFA, flat and curved triangles: input impedance, gain cuts, mesh view | `python3 pifa/conformal.py` (`--png pifa.png`: plots, needs matplotlib; `--mesher gmsh`: gmsh mesh, graded to the edges) |
| `patch/` | inset-fed patch (PS-GIBC reference, example 1), system T, delta gap on the wall strip: Y_in, S11, power split | `python3 patch/inset.py` (`--cell 1,0.5`: reference meshes; `--png patch.png`: mesh, Y_in; `--mesher gmsh`: gmsh mesh; `--copper 0.035`: 35 um copper, GIBC) |
| `yagi/` | 3-element Yagi-Uda from STL (PEC strips, two ports, reflector load, optional radome shell) against a thin-wire MoM (`wire.py`): Z_in, Y, gain, F/B, stage times | `python3 yagi/yagi.py` (`--load 0-20j`; `--radome 3`; `--png yagi.png`; `--check`) |
| `mom_core/` | shared engine: region model (face types PEN, PEC, PMC, GIBC with IE control; open sheets, junctions; metal interfaces, gap port), threaded C fill (flat, curved), plane-wave, far and near fields; modules behind `model.py`: media, faces, sheets, junctions, sources, ports, core; basis files shared with `curved/`; mesh view `view.py`; PDF report `report.py`; command line `cli.py` | `python3 mom_core/test_core.py` |
| `mesh_core/` | STL to case: gmsh remeshes named STL solids (one solid = one face) at λ/n, flat or curved; ports; mesh checks. Case = `.npz` arrays + `.json` labels and properties; `Case.model()` gives the `mom_core` model and ports | `python3 mesh_core/mesh.py` (needs `pip install gmsh`; `SPEC.json --out PATH`) or `python3 mesh_core/case.py` (`--csv DIR`) |
| `gates/` | CI gates: accuracy, instruction counts, SIMD, coverage, skips, bits, gateways, bench | `python3 gates/accuracy.py`, `python3 gates/accuracy_curved.py` |
| `curved/` | Python prototype of the curved routes (handbook chapter 8, Curved triangles) | `make curved` |

One problem, two codes:

| problem | prototype in `curved/` (NumPy, no library call; the library is tested against it) | benchmark of the library |
|---|---|---|
| PEC sphere against Mie | `run.py` | `sphere/icosphere.py` |
| conformal PIFA (`pifa/layout.py`) | `pifa.py` | `pifa/conformal.py` |
| accuracy of the frozen orders | `accuracy.py` | `gates/accuracy_curved.py` |

## New benchmark

| step | rule |
|---|---|
| script | template `pifa/conformal.py`: `run` returns a dict with `N`, `times` and the errors; `main` ends with `cli.finish` (gates, JSON, exit code 0 or 1) |
| import path | `sys.path[:0] = [HERE, os.path.join(HERE, os.pardir, 'mom_core')]` before the imports |
| table | one line with a limit in `SUITE` of `run.py` |
| test | `test_<name>.py` beside it; `add_test` in `CMakeLists.txt`, label `slow` |
| texts | row in the table above; handbook section; node in `kg/bench/` |
