# Benchmarks and examples

`make build` builds this folder with the kernel; `make test` runs its checks. Each script runs with no
arguments in seconds; `--help` lists the options. Python needs NumPy and SciPy.

| folder | content | first command |
|---|---|---|
| `examples/` | tutorial: plate RCS in C, C++, Fortran, Python, Octave | `python3 examples/plate.py` |
| `sphere/` | layered sphere (any layers, PEC/PMC core, dipoles) against its exact series; wizard window; PEC icosphere reference | `python3 sphere/wizard.py` (needs tkinter, matplotlib) or `python3 sphere/layered.py` |
| `pifa/` | conformal PIFA on curved triangles | `python3 pifa/curved_pifa.py` |
| `mom_core/` | shared engine: region model (faces PEC, PMC, dielectric), threaded C fill (flat, curved), plane-wave, far and near fields | `python3 mom_core/test_model.py` |
| `gates/` | CI gates: accuracy, instruction counts, SIMD, coverage, bits | `python3 gates/accuracy.py` |
| `curved/` | Python prototype of the curved routes (handbook ch. 12) | `make curved` |
