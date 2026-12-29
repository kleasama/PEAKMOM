---
name: handbook
description: Edit the PEAKMOM handbook docs/peakmom.tex and keep it equal to code. Use for any doc change.
---

# Handbook

| rule | detail |
|---|---|
| single source | `docs/peakmom.tex`; README and CONTRIBUTING point to it |
| numbering | chapters, equations, algorithms, tables numbered; each has `\label{ch:|sec:|eq:|alg:|tab:...}` |
| cite | `\ref`, `\eqref` only; never a hard number |
| style | tables over prose; British English; no "now", "today", "new" |
| labels | rename a label: update `doc` in `kg/` in the same commit |
| numbers | measured table: command in `sec:runs`; run it again after an order or speed change |
| tutorial | `docs/tutorial.html` cites handbook numbers: `python3 kg/check.py --aux docs/build/peakmom.aux` |
| sync | every code diff has its doc diff: orders, status codes, source map (`tab:src`), suites (`tab:suites`) |

Build: `cd docs && latexmk -pdf -halt-on-error -outdir=build peakmom.tex` (CI: `manual.yml`). Copy `build/peakmom.pdf` to `docs/peakmom.pdf` and commit it.
Then run `python3 kg/check.py`.
