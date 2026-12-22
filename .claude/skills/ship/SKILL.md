---
name: ship
description: Commit, push, open a PR and merge in PEAKMOM. Use at the end of every change.
---

# Ship

1. Branch from `master`. One commit per step. One PR per thread.
2. Commit `<area>: <summary>`, lower case. Areas: `kernel perf physics test build ci gates validation docs kg release`, or a `benchmark/` folder (`mom_core sphere curved ...`).
   Body: mechanism and measured effect, <= 5 lines. Author Klearchos Samaras. No co-author lines.
3. Before push: `make build test`, `python3 kg/check.py`.
4. PR body: table of change | evidence. No prose paragraphs.
5. PR CI: `linux`, `valgrind`, `coverage`, and `manual.yml` if its paths change. `macos`, `windows`,
   `windows-intel` run on `master`; no dispatch needed (optional for build or packaging changes).
6. Merge (squash), no need to ask: PR CI green and results bit-equal or inside the frozen 1e-6 gate.
   Then check the `master` run: red is fixed before the thread ends (issue `ci failed on master`;
   macOS with no runner: `retry.yml` re-runs it).
   Ask the owner first for a change to maths, accuracy, API or kernel orders.
7. Never skip, disable or loosen a test or gate to get green.
