---
name: kg
description: Read or sharpen the PEAKMOM knowledge graph (kg/). Use before any code, test or doc change, and after it to update nodes.
---

# Knowledge graph

## Node

| key | edge | value |
|---|---|---|
| `id` | | `<area>.<concept>[.<part>]`, unique |
| `is` | | one line, <= 100 chars, no verbs of intent |
| `src` | implements | `path` or `path#symbol` (symbol: word in code, not in a comment; any case) |
| `doc` | defined-in | `\label` in `docs/peakmom.tex` |
| `uses` | depends-on | node ids |
| `tests` | tested-by | node ids; a `kernel/src` node needs one; a suite `uses` helpers only |
| `val` | | map of constants (orders, thresholds), strings <= 40 chars; no measured results: cite their table in `doc` |
| `reuse` | | `true`: portable to EZMoM (RWG, nxRWG) |

No other keys. One concept per node. `uses` points down: no cycles.

## Read

1. `python3 kg/check.py --show <id>`: node and incoming edges.
2. No id yet: `--find <word>` lists the nodes of a file, symbol or label.
3. Follow `uses` one level. Open `doc` and `src` only for the nodes in scope.

## Write

1. File by area: `theory/`, `routes/`, `numerics/`, `api/`, `verify/`, `build/`, `bench/` (benchmark/ codes). New area: new folder.
2. Add or edit nodes. Every new source, test, script or workflow file needs a `src` entry.
3. `python3 kg/check.py && (cd kg && python3 -m unittest -q)`. Fix all faults.
4. A handbook number in `docs/tutorial.html` needs its label in the `NUMBERS` lines there; CI compares them with the built handbook.
5. Commit `kg: <summary>`.

## Reuse in EZMoM

Copy nodes with `reuse: true`; drop `src` and `doc` that the target repo lacks; run its check.
