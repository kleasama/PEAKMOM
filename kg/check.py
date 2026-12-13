"""Knowledge-graph check and query.

    python3 kg/check.py              check every node and uses cycles; exit 1 on a fault
    python3 kg/check.py --show ID    print a node, its edges and the nodes that point at it
"""
import re
import sys
from pathlib import Path

import yaml

KEYS = {"id", "is", "src", "doc", "uses", "tests", "val", "reuse"}
EDGES = ("uses", "tests")
TEX = "docs/peakmom.tex"
COVER = ("kernel/src/*", "kernel/src/gen/*", "kernel/peakmom*", "kernel/test/test_*", "kernel/test/gen/*",
         "benchmark/gates/*", "benchmark/sphere/*", "benchmark/pifa/*", "benchmark/patch/*",
         "benchmark/mom_core/*", "benchmark/mesh_core/*", "benchmark/examples/*",
         "benchmark/curved/*.py", ".github/workflows/*.yml",
         ".claude/agents/*.md", ".claude/skills/*/SKILL.md")


def load(root):
    nodes, faults = {}, []
    for f in sorted((root / "kg").rglob("*.yaml")):
        for n in yaml.safe_load(f.read_text()) or []:
            i = n.get("id")
            if not i:
                faults.append(f"{f.relative_to(root)}: node without id")
            elif i in nodes:
                faults.append(f"{i}: duplicate id")
            else:
                nodes[i] = n
    return nodes, faults


def check(root):
    nodes, faults = load(root)
    tex = (root / TEX).read_text() if (root / TEX).exists() else ""
    labels = set(re.findall(r"\\label\{([^}]+)\}", tex))
    used = set()
    for i, n in nodes.items():
        bad = set(n) - KEYS
        if bad:
            faults.append(f"{i}: unknown keys {sorted(bad)}")
        if not isinstance(n.get("is"), str) or len(n["is"]) > 100:
            faults.append(f"{i}: 'is' missing or over 100 chars")
        for e in EDGES:
            faults += [f"{i}: {e} -> missing node {t}" for t in n.get(e, []) if t not in nodes]
        faults += [f"{i}: doc -> missing label {d}" for d in n.get("doc", []) if d not in labels]
        for s in n.get("src", []):
            path, _, sym = s.partition("#")
            p = root / path
            if not p.is_file():
                faults.append(f"{i}: src -> missing file {path}")
                continue
            used.add(path)
            if sym and not re.search(rf"\b{re.escape(sym)}\b", p.read_text(), re.I):
                faults.append(f"{i}: src -> missing symbol {s}")
    faults += cycles(nodes)
    for g in COVER:
        for p in sorted(root.glob(g)):
            r = p.relative_to(root).as_posix()
            if p.is_file() and r not in used:
                faults.append(f"{r}: no node names this file")
    return faults


def cycles(nodes):
    """One fault per uses cycle found by depth-first search."""
    state, out = {}, []

    def visit(i, path):
        state[i] = 1
        for j in nodes[i].get("uses", []):
            if state.get(j) == 1:
                out.append("uses cycle: " + " -> ".join(path[path.index(j):] + [j]))
            elif j in nodes and not state.get(j):
                visit(j, path + [j])
        state[i] = 2

    for i in nodes:
        if not state.get(i):
            visit(i, [i])
    return out


def show(root, i):
    nodes, _ = load(root)
    if i not in nodes:
        return None
    out = [yaml.safe_dump(nodes[i], sort_keys=False).rstrip()]
    for j, n in nodes.items():
        for e in EDGES:
            if i in n.get(e, []):
                out.append(f"<- {e} {j}: {n['is']}")
    return out


def main(argv, root=Path(__file__).resolve().parents[1]):
    if argv[:1] == ["--show"] and len(argv) == 2:
        out = show(root, argv[1])
        print("\n".join(out or [f"{argv[1]}: no such node"]))
        return 0 if out else 1
    faults = check(root)
    print("\n".join(faults) or "kg: ok")
    return 1 if faults else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
