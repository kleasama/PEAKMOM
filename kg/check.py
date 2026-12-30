"""Knowledge-graph check and query.

    python3 kg/check.py              check every node, test links and uses cycles; exit 1 on a fault
    python3 kg/check.py --show ID    print a node, its edges and the nodes that point at it
    python3 kg/check.py --find WORD  nodes with WORD in id, src or doc (a file, symbol or label)
    python3 kg/check.py --aux FILE   handbook numbers in docs/tutorial.html against the LaTeX aux file
"""
import re
import sys
from pathlib import Path

import yaml

KEYS = {"id", "is", "src", "doc", "uses", "tests", "val", "reuse"}
EDGES = ("uses", "tests")
TEX = "docs/peakmom.tex"
TUTORIAL = "docs/tutorial.html"
COVER = ("kernel/src/*", "kernel/src/gen/*", "kernel/peakmom*", "kernel/test/test_*", "kernel/test/gen/*",
         "kernel/CMake*", "kernel/*.m", "kernel/*.def", "Makefile", "benchmark/*.txt",
         "benchmark/*.py", "benchmark/gates/*", "benchmark/sphere/*", "benchmark/pifa/*", "benchmark/patch/*",
         "benchmark/yagi/*", "benchmark/mom_core/*", "benchmark/mesh_core/*", "benchmark/examples/*",
         "benchmark/curved/*.py", ".github/workflows/*.yml",
         ".claude/agents/*.md", ".claude/skills/*/SKILL.md")
CITE = ("kernel/src/*.f90", "kernel/src/*.inc", "kernel/peakmom*", "kernel/test/*.f90", "benchmark/**/*.py",
        "benchmark/**/*.c")
REF = re.compile(r"\b(?:sec|ch|tab|eq|alg|fig):[A-Za-z][\w-]*")
WORD = r"\b(?:[Ee]qs?\.|[Ss]ection|[Tt]able|[Cc]hapter|Algorithm)\s*\(?\d+\.\d+"
NUM = {".f90": re.compile(rf"!.*(?:{WORD}|\(\d+\.\d+\))"), ".py": re.compile(WORD), ".c": re.compile(WORD)}
MARK = {".f90": "!", ".inc": "!", ".py": "#", ".c": "//", ".h": "//", ".m": "%"}   # comment to end of line
PLACE = r"\(\d+\.\d+\)|(?:Section|Algorithm|chapter|Appendix) [A-Z\d][\d.]*"        # number of a handbook item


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
        faults += [f"{i}: val {v}" for v in values(n.get("val", {}))]
        if n.get("reuse", True) is not True:
            faults.append(f"{i}: 'reuse' is true or absent")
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
            if sym and not re.search(rf"\b{re.escape(sym)}\b", code(p), re.I):
                faults.append(f"{i}: src -> missing symbol {s}")
    faults += untested(nodes) + cycles(nodes)
    for g in COVER:
        for p in sorted(root.glob(g)):
            r = p.relative_to(root).as_posix()
            if p.is_file() and r not in used:
                faults.append(f"{r}: no node names this file")
    faults += cites(root, labels) + numbers(root, labels)
    return faults


def values(v, top=True):
    """Faults of val: a map of short constants, no prose or measured results."""
    if isinstance(v, dict):
        return [f for x in v.values() for f in values(x, False)]
    if top:
        return ["is no map"]
    if isinstance(v, list):
        return [f for x in v for f in values(x, False)]
    return ["has an empty value"] if v is None else [f"over 40 chars: {v}"] if len(str(v)) > 40 else []


def code(p):
    """Text of p without its line comments."""
    m = MARK.get(p.suffix)
    return re.sub(rf"(?m){'' if m == '!' else '^ *'}{m}.*", "", p.read_text()) if m else p.read_text()


def untested(nodes):
    """Nodes of kernel/src with no tests edge; suites of kernel/test that no node points at."""
    names = lambda n, d: any(s.startswith(d) for s in n.get("src", []))
    used = {j for n in nodes.values() for e in EDGES for j in n.get(e, [])}
    return ([f"{i}: kernel/src node with no test" for i, n in nodes.items()
             if names(n, "kernel/src/") and not n.get("tests")]
            + [f"{i}: suite that no node names" for i, n in nodes.items()
               if names(n, "kernel/test/test_") and i not in used])


def cites(root, labels):
    """Handbook citations in code: labels only, each defined."""
    out = []
    for g in CITE:
        for p in sorted(root.glob(g)):
            r = p.relative_to(root).as_posix()
            num = NUM.get(p.suffix, NUM[".f90"])
            for n, line in enumerate(p.read_text().splitlines(), 1):
                out += [f"{r}:{n}: missing label {x}" for x in REF.findall(line) if x not in labels]
                if num.search(line):
                    out.append(f"{r}:{n}: number in place of a label")
    return out


def numbers(root, labels, aux=None):
    """Handbook numbers in the ref lines of the tutorial: each in its table NUMBERS (place=label);
    with the text of the aux file, each equal to the number of its label."""
    p = root / TUTORIAL
    text = p.read_text() if p.exists() else ""
    table = dict(re.findall(rf"({PLACE})=([\w:-]+)", "".join(re.findall(r"// NUMBERS .*", text))))
    used = set(re.findall(PLACE, "".join(re.findall(r"ref:'.*", text))))
    out = [f"{TUTORIAL}: {x} not in NUMBERS" for x in sorted(used - set(table))]
    out += [f"{TUTORIAL}: missing label {x}" for x in table.values() if x not in labels]
    if aux is not None:
        real = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^{}]*)\}", aux))
        out += [f"{TUTORIAL}: {k}: {x} is {real.get(x)}" for k, x in table.items()
                if real.get(x) != k.split()[-1].strip("()")]
    return out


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


def find(root, word):
    nodes, _ = load(root)
    return [f"{i}: {n['is']}" for i, n in nodes.items()
            if any(word.lower() in s.lower() for s in [i] + n.get("src", []) + n.get("doc", []))]


def main(argv, root=Path(__file__).resolve().parents[1]):
    if argv and (len(argv) != 2 or argv[0] not in ("--show", "--find", "--aux")):
        print(__doc__)
        return 2
    if argv and argv[0] != "--aux":
        out = (show if argv[0] == "--show" else find)(root, argv[1])
        print("\n".join(out or [f"{argv[1]}: no such node"]))
        return 0 if out else 1
    if argv:
        aux = Path(argv[1]).read_text()
        faults = numbers(root, set(re.findall(r"\\newlabel\{([^}]+)\}", aux)), aux)
    else:
        faults = check(root)
    print("\n".join(faults) or "kg: ok")
    return 1 if faults else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
