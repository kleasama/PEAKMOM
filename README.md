# PEAKMOM

Galerkin MoM integrals over flat triangles: C-ABI library, Fortran 2018, no dependencies. Mesh, assembly and solver stay with the caller.

## Build

```sh
make build test     # gfortran >= 13, gcc, CMake >= 3.22, Ninja; libraries in lib/
```

## API

Declarations: `kernel/peakmom.h`. Complex k, $e^{-\mathrm{i}\omega t}$. Status 0 is success.

| callback | returns |
|---|---|
| `peakmom_eval_tested_pair` | tested EFIE, MFIE blocks of one triangle pair |
| `peakmom_eval_point_moments` | potentials of one triangle at points |
| `peakmom_eval_pw_moments` | plane-wave moments of one triangle, many directions |

## Handbook

`docs/peakmom.pdf` (source `docs/peakmom.tex`).

## Licence

BSD 3-Clause (`LICENSE`).
