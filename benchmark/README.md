# Benchmarks and examples

`make build` builds this folder with the kernel; `make test` runs its checks. Each script runs with no
arguments in seconds; `--help` lists the options. Python needs NumPy and SciPy.

| folder | content | first command |
|---|---|---|
| `examples/` | tutorial: plate RCS in C, C++, Fortran, Python, Octave | `python3 examples/plate.py` |
| `sphere/` | spheres against Mie: PEC, dielectric, coated with a dipole, curved | `python3 sphere/icosphere.py` |
| `pifa/` | conformal PIFA on curved triangles | `python3 pifa/curved_pifa.py` |
| `mom_core/` | shared engine: threaded C fill (flat, curved), plane-wave, far and near fields | `python3 mom_core/test_engine.py` |
| `gates/` | CI gates: accuracy, instruction counts, SIMD, coverage, bits | `python3 gates/accuracy.py` |
| `curved/` | Python prototype of the curved routes (handbook ch. 12) | `make curved` |
