---
name: accuracy-gate
description: Prove a PEAKMOM kernel change keeps the 1e-6 contract and cost. Use for any change to orders, routes or quadrature.
---

# Accuracy and cost gate

| gate | command | pass |
|---|---|---|
| quick | `python3 kernel/validation/accuracy.py --n 3` | exit 0 |
| contract | `python3 kernel/validation/accuracy.py --n 24 --kd 0.5,3,12,24 --seed S`, S = 1, 2, 4, 5 | exit 0 each |
| cost | `make build MARCH=`, then `python3 kernel/validation/instr.py --compare kernel/validation/data/instr.json` | exit 0 (rise <= 0.5 %) |
| cost fell | same, exit 2 | `--save kernel/validation/data/instr.json`; commit it |
| physics | `python3 kernel/validation/sphere.py --levels 1 --ka 1` | matches Mie |

Order change:
1. Edit `frz_*` in `kernel/src/pm_moments.f90` only. No run-time ladder, estimate or tol.
2. Run contract and cost gates. Report worst eps and instr/pair before and after as a table.
3. Update `tab:fixed` or `tab:band` in `docs/peakmom.tex` and `val` of `orders.*` in `kg/numerics/orders.yaml`.
