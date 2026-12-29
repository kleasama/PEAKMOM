---
name: accuracy-gate
description: Prove a PEAKMOM kernel change keeps the 1e-6 contract and cost. Use for any change to orders, routes or quadrature.
---

# Accuracy and cost gate

| gate | command | pass |
|---|---|---|
| quick | `python3 benchmark/gates/accuracy.py --n 3` | exit 0 |
| contract | `python3 benchmark/gates/accuracy.py --n 24 --seed S`, S = 1 to 6 | exit 0 each |
| p 2, 3 | `python3 benchmark/gates/accuracy.py --n 8 --p 2,3 --seed S`, S = 1 to 3 | exit 0 each |
| curved | `python3 benchmark/gates/accuracy_curved.py --seed S`, S = 1 to 3 (5 to 10 min each; quick: `--n 2`) | exit 0 each |
| cost | `make build MARCH=sse2`, then `python3 benchmark/gates/instr.py --compare benchmark/gates/instr.json` | exit 0 (rise <= 0.5 %) |
| cost fell | same, exit 2 | `--save benchmark/gates/instr.json`; commit it |
| physics | `python3 benchmark/sphere/icosphere.py --level 1 --ka 1 --form 'L,nK,L|nK'` | matches Mie |

Order change:
1. Edit `frz_*` in `kernel/src/pm_orders.f90` only (curved: the tables at the head of `pm_corders.f90`). No run-time ladder, estimate or tol.
2. Order 32 is no truth: the near remainder and a missing sinh centre keep their error. Use the gate.
3. Run contract and cost gates. Report worst eps and instr/pair before and after as a table.
4. Update `tab:fixed` or `tab:band` (curved: `tab:cv-nord`, `tab:cv-ftouch`, `tab:cv-ffar`) in `docs/peakmom.tex` and `val` of `orders.*` in `kg/numerics/orders.yaml`.
