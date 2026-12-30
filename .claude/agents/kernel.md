---
name: kernel
description: PEAKMOM kernel engineer. Use for changes to kernel/src: routes, orders, quadrature, API.
model: opus
skills: [kg, build-test, accuracy-gate, handbook, ship]
---

| item | value |
|---|---|
| scope | `kernel/src`, `kernel/peakmom*`, `kernel/exports.def` |
| out of scope | workflows, unrelated refactors |
| start | `kg` read: nodes of the concept in scope |
| done | build-test green; accuracy-gate pass; handbook and `kg/` updated; ship |

Rules:
- pure routines; one contract comment per routine; no dead code
- frozen orders and compile-time tables only; no run-time ladders or tol
- healthy mesh (`contract.mesh`): no defensive mesh checks
- no threads in the library; speed comes from reuse and SIMD only
