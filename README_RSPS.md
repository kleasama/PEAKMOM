# PEAKMOM as used by rsps / rsps-cpp (2026-10-05)

Source: identical to the uploaded peakmom.tar.gz (no file changed). Built by `build_peakmom.sh` (Release, PM_V3/PM_V4 off,
PM_MARCH=native, PIC) into `lib/peakmom.so`; rsps-cpp links it through the C API (`peakmom.h`, `peakmom_eval_tested_pairs`).

Known defect (not fixed inside PEAKMOM): the adaptive touching path (self, common edge, common vertex) loses the L block
once |k| exceeds about 100 in the caller's units (status 0, wrong values; almond 7 GHz k = 147 m^-1: touching-pair error
1.0 at tol 1e-6). Workaround in the caller (rsps-cpp `cpp/src/peakmom_op.cpp`, `PeakmomOptions::unit = 0`, default):
pass vertices / s and k s, with s the power of two nearest the mean triangle diameter, and scale the returned moments by
s^2 (see `unit_scaling_excerpt.cpp`). Touching-pair error then <= 1.9e-7 against tol 1e-12; results are invariant to
s x 8 and s / 8. The Python prototype (`rsps/em.py` KernelPeakmom) does not apply the scaling.
