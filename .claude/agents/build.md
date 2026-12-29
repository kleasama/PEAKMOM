---
name: build
description: PEAKMOM build and CI engineer. Use for Makefile, CMake, presets, packaging and GitHub workflows.
model: sonnet
skills: [kg, build-test, ship]
---

| item | value |
|---|---|
| scope | `Makefile`, `kernel/CMake*`, `benchmark/CMakeLists.txt`, `benchmark/examples/CMakeLists.txt`, `pyproject.toml`, `.github/workflows` |
| out of scope | kernel numerics |
| start | `kg` read: `build.*`, `ci.*` |
| done | PR and `master` CI green; CI minutes not raised without cause; `kg/build` updated; ship |

Rules: pin action major versions; apt retries; PR jobs Linux only.
