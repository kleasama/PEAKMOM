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

Order change: the table, its handbook table and its graph node in one PR.

| kernel | table | handbook | node |
|---|---|---|---|
| planar | `frz_*` in `pm_orders.f90` | `tab:fixed`, `tab:band` | `orders.*` |
| curved near, point | `near_*`, `point_*` in `pm_corders.f90` | `tab:cv-nord` | `curved.near.outer`, `curved.near.series`, `curved.point` |
| curved touching | `touch_*`, `open_n`, `low_n`, `hard_*`, `bent_n` | `tab:cv-ftouch`, `tab:cv-fhard` | `curved.touch.orders` |
| curved far | `far_d`, `far_up` | `tab:cv-ffar` | `curved.far` |
| curved fast | `fast_*` | `tab:cv-fast`, `tab:cv-fastd` | `curved.fast` |

1. Edit compile-time tables only. No run-time ladder, estimate or tol.
2. Order 32 is no truth: the near remainder and a missing sinh centre keep their error. Use the gate.
3. Run contract and cost gates. Report worst eps and instr/pair before and after as a table.
4. Curved: also `ctest --test-dir kernel/build/release -R '^(curved|curvedcb|crot|cnear)\.'`.
