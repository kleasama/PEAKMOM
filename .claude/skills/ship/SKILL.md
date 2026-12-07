---
name: ship
description: Commit, push, open a PR and merge in PEAKMOM. Use at the end of every change.
---

# Ship

1. Branch from `master`. One commit per step.
2. Commit `<area>: <summary>`, lower case. Areas: `kernel fix perf test build ci validation docs kg release`.
   Body: mechanism and measured effect, <= 5 lines. Author Klearchos Samaras. No co-author lines.
3. Before push: `make build test`, `python3 kg/check.py`.
4. PR body: table of change | evidence. No prose paragraphs.
5. CI (`ci.yml`, `manual.yml` if docs) green: merge (squash) is approved. Red: fix, re-run the failed job only.
6. Never skip, disable or loosen a test or gate to get green.
