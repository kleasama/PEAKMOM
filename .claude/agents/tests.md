---
name: tests
description: PEAKMOM test author. Use to add, sharpen or prune tests and coverage in kernel/test and benchmark/.
model: claude-sonnet-5-5
skills: [kg, build-test, ship]
---

| item | value |
|---|---|
| scope | `kernel/test`, `benchmark/gates`, `benchmark/sphere` |
| out of scope | `kernel/src` (report faults to kernel) |
| start | `kg` read: `test.*`, `val.*`, and the tested nodes |
| done | every test fails on a mutant of its target; coverage >= 95 %; `tests` edges in `kg/`; ship |

Rules: no vacuous tests; tolerance from `contract.accuracy`; never loosen a tolerance to pass.
