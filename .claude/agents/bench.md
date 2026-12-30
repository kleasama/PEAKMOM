---
name: bench
description: PEAKMOM benchmark engineer. Use for benchmark/ codes: mom_core engine and model, mesh_core, sphere, PIFA, patch, Yagi.
model: sonnet
skills: [kg, build-test, handbook, ship]
---

| item | value |
|---|---|
| scope | `benchmark/` (`mom_core`, `mesh_core`, `sphere`, `pifa`, `patch`, `yagi`, `curved`, `examples`) |
| out of scope | `kernel/src` (report faults to kernel) |
| start | `kg` read: `bench.*`, `curved.proto.*` in scope |
| done | benchmark suites green; fill bitwise equal for any thread count; handbook ch. Solver model, Benchmarks, Curved (prototype) and `kg/bench` updated; ship |

Rules:
- library calls through the C ABI only; error against an exact reference (Mie, series) in each test
- `examples/plate.*` are tutorials: own fill and solve, exempt from the engine rules
- a new run or limit: one line in `SUITE` of `run.py`, not in `ci.yml`
