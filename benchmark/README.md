# Benchmarks and examples

`make build` builds this folder with the kernel; `make test` runs its checks. Each script runs with no
arguments; `--help` lists the options. Install the Python packages once:
`pip install numpy scipy mpmath matplotlib gmsh`. Without mpmath or SciPy the `model_*` suites are skipped.

`python3 run.py [ci|nightly|validate]` runs all benchmarks from one table of commands and limits, and prints N,
times, and the value nearest to its limit (`reports/suite.md`). `make gates` = what CI runs; `make validate`: more
meshes and degrees; `nightly` needs gmsh.

`--report [PDF]` (layered, junction, junction_plots, octants, icosphere, PIFA, patch, Yagi): PDF report with geometry, mesh, results, run times,
machine and commit; default `reports/<script>_<date>_<commit>.pdf`. Needs matplotlib and LaTeX.
`--max KEY=LIMIT` (icosphere, layered, junction, octants, PIFA, patch, Yagi; repeatable): exit 1 if a run is above the limit, NaN, or has no value; `--json FILE` holds the keys.
`--threads N`: default 0 (`OMP_NUM_THREADS` if set, else all cores); `icosphere.py` alone 1 (time per pair of one core).
`--phase DEG`: surface current in the report at the time wt = DEG (default 0).

Commands from this folder. Time: 2 to 4 cores, no arguments. All need NumPy; "needs" lists the rest.

| folder | content | first command | needs | time |
|---|---|---|---|---|
| `examples/` | tutorial: plate RCS in C, C++, Fortran, Python, Octave; `curved.m`: gateway check of the curved commands, not a tutorial | `python3 examples/plate.py` | | 1 s |
| `sphere/` | spheres against exact series: table below | `python3 sphere/icosphere.py` | SciPy | 1 s |
| `pifa/` | conformal PIFA, flat and curved triangles: input impedance, gain cuts, mesh view | `python3 pifa/conformal.py` (`--png pifa.png`: plots; `--mesher gmsh`: mesh graded to the edges) | | 2 s |
| `patch/` | inset-fed patch (PS-GIBC reference, example 1), system T, delta gap on the wall strip: Y_in, S11, power split | `python3 patch/inset.py` (`--cell 1,0.5`: reference meshes; `--png patch.png`: mesh, Y_in; `--mesher gmsh`; `--copper 0.035`: 35 um copper, GIBC) | | 16 s |
| `yagi/` | 3-element Yagi-Uda from STL (PEC strips, two ports, reflector load, optional radome shell) against a thin-wire MoM (`wire.py`): Z_in, Y, gain, F/B, stage times | `python3 yagi/yagi.py` (`--load 0-20j`; `--radome 3`; `--png yagi.png`; `--check`) | gmsh | 2 s |
| | figures of the Yagi-Uda, in `reports/yagi_plots` | `python3 yagi/plots.py` (`--fast`: coarse) | gmsh, matplotlib | 2 min |
| `mom_core/` | shared engine and region model: table below | `python3 mom_core/test_faces.py Registry` | SciPy, mpmath | 3 s |
| `mesh_core/` | STL to case: gmsh remeshes named STL solids (one solid = one face) at λ/n, flat or curved; ports; mesh checks. Case = `.npz` arrays + `.json` labels and properties; `Case.model()` gives the `mom_core` model and ports | `python3 mesh_core/mesh.py` (`SPEC.json --out PATH`) or `python3 mesh_core/case.py` (`--csv DIR`) | gmsh (`mesh.py`) | 1 s |
| `gates/` | CI gates: accuracy, instruction counts, SIMD, coverage, skips, bits, gateways, bench; cost of the curved entries (`cost_curved.py`) | `python3 gates/accuracy.py`, `python3 gates/accuracy_curved.py` | | 1 min |
| `curved/` | Python prototype of the curved routes (handbook, chapter Curved triangles) | `make curved` (repository root) | coverage | 1 min |

| `sphere/` script | content | command | needs |
|---|---|---|---|
| `icosphere.py` | PEC sphere against Mie | `python3 sphere/icosphere.py --level 2 --form 'L\|nK'` | SciPy |
| `layered.py` | any layers, lossy media, PEC, PMC, IBC core, GIBC sheets, dipoles | `python3 sphere/layered.py` (`--spec sphere/coated.json`, `ibc.json`, `gibc.json`; `--mesh m.png`; `--mesher gmsh --n 10`) | SciPy, mpmath |
| `wizard.py` | the same with a window | `python3 sphere/wizard.py` (no window: `--png r.png`) | also tkinter, matplotlib |
| `junction.py` | coated sphere cut at z = 0, PEC or IBC core at junction edges | `python3 sphere/junction.py` | SciPy, mpmath |
| `junction_plots.py` | PMCHWT, PS, CPS on that sphere: figures in `reports/junction_plots`; more than 5 min | `python3 sphere/junction_plots.py --fast` | also matplotlib |
| `octants.py` | sphere cut into 8 regions: multi-region junctions | `python3 sphere/octants.py` | SciPy, mpmath |

Two kinds of `--spec` file: `layered.py` (`k0`, lengths in its unit; the three JSON files) and `wizard.py`
(`freq` in GHz, mm; saved by its window). One does not read the other.

| `mom_core/` file | content |
|---|---|
| `engine.c`, `engine.py` | threaded fill (flat, curved), plane-wave, far and near fields, solve |
| `model.py` | public names of the region model: face types PEN, PEC, PMC, GIBC with an integral equation each; open sheets, junctions, gap port |
| `media.py`, `faces.py`, `sheets.py`, `junctions.py`, `sources.py`, `ports.py`, `core.py` | parts of the model; tests `test_<module>.py` |
| `basis.py`, `geometry.py`, `quad.py`, `rt.py` | basis, geometry, rules; shared with `curved/` |
| `cli.py`, `report.py`, `view.py` | command line, PDF report, mesh view |
| `testlib.py`, `once.py` | helpers of the tests |
| `rim.py` | a study, not engine: makes handbook table `tab:rim`; 3 min |
| `tables.py` | a study: values of the handbook tables that no other script prints; `python3 mom_core/tables.py deembed` (1 s), `all` (about 1 h) |

New formulation or face type: the docstring of `model.py`. The `model_*` suites take minutes; `Registry` above
is the fast check of the face table.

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
| test style | name = the claim; docstring = set-up, then "measured x, bound y"; a bound with no measured value gets a comment. `assert_allclose` with `atol`: also `rtol=0` |
| texts | row in the tables above; handbook section; node in `kg/bench/` |
