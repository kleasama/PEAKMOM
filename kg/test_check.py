"""Tests of kg/check.py: each fault class on a small tree, and the real graph."""
import tempfile
import unittest
from pathlib import Path

import check

TEX = r"\label{sec:a}"
SRC = "module m\ncontains\nsubroutine foo()\nend subroutine\nend module\n"
NODE = "- id: a\n  is: x\n  src: [kernel/src/m.f90#foo]\n  doc: [sec:a]\n  tests: [a]\n"


class Tree(unittest.TestCase):
    def tree(self, graph, src=SRC):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        r = Path(d.name)
        for p, t in {"docs/peakmom.tex": TEX, "kernel/src/m.f90": src, "kg/g.yaml": graph}.items():
            (r / p).parent.mkdir(parents=True, exist_ok=True)
            (r / p).write_text(t)
        return r

    def faults(self, graph, **kw):
        return check.check(self.tree(graph, **kw))

    def test_ok(self):
        self.assertEqual(self.faults(NODE), [])

    def test_symbol_case_insensitive(self):
        self.assertEqual(self.faults(NODE.replace("#foo", "#FOO")), [])

    def test_missing_symbol(self):
        self.assertEqual(self.faults(NODE.replace("#foo", "#fo")),
                         ["a: src -> missing symbol kernel/src/m.f90#fo"])

    def test_missing_file(self):
        f = self.faults(NODE.replace("m.f90#", "n.f90#"))
        self.assertIn("a: src -> missing file kernel/src/n.f90", f)
        self.assertIn("kernel/src/m.f90: no node names this file", f)

    def test_missing_label(self):
        self.assertEqual(self.faults(NODE.replace("sec:a", "sec:b")),
                         ["a: doc -> missing label sec:b"])

    def test_cite(self):
        src = SRC + "! eq. 8.1, sec:a\n! tab:z\n"
        self.assertEqual(self.faults(NODE, src=src),
                         ["kernel/src/m.f90:6: number in place of a label",
                          "kernel/src/m.f90:7: missing label tab:z"])

    def test_dangling_edge(self):
        self.assertEqual(self.faults(NODE + "  uses: [b]\n"),
                         ["a: uses -> missing node b"])

    def test_untested(self):
        """A kernel/src node needs a tests edge or a suite that uses it; another user is no test."""
        bare = NODE.replace("  tests: [a]\n", "")
        bad = ["a: kernel/src node with no test"]
        self.assertEqual(self.faults(bare), bad)
        user = "- id: t\n  is: y\n  src: [%s]\n  uses: [a]\n"
        r = self.tree(bare + user % "kernel/test/test_m.f90")
        (r / "kernel/test").mkdir()
        (r / "kernel/test/test_m.f90").write_text("")
        self.assertEqual(check.check(r), [])
        self.assertEqual(self.faults(bare + user % "docs/peakmom.tex"), bad)

    def test_cycle(self):
        g = NODE + "  uses: [b]\n- id: b\n  is: y\n  uses: [c]\n- id: c\n  is: z\n  uses: [b]\n"
        self.assertEqual(self.faults(g), ["uses cycle: b -> c -> b"])

    def test_bad_keys_and_is(self):
        f = self.faults(NODE.replace("is: x", "is: " + "y" * 101) + "  why: z\n")
        self.assertEqual(f, ["a: unknown keys ['why']", "a: 'is' missing or over 100 chars"])

    def test_duplicate_and_no_id(self):
        f = self.faults(NODE + NODE + "- is: z\n")
        self.assertIn("a: duplicate id", f)
        self.assertIn("kg/g.yaml: node without id", f)

    def test_show(self):
        r = self.tree(NODE + "- id: b\n  is: y\n  uses: [a]\n")
        out = check.show(r, "a")
        self.assertIn("<- uses b: y", out)
        self.assertIsNone(check.show(r, "c"))
        self.assertEqual(check.main(["--show", "a"], r), 0)
        self.assertEqual(check.main(["--show", "c"], r), 1)

    def test_main_exit(self):
        self.assertEqual(check.main([], self.tree(NODE)), 0)
        self.assertEqual(check.main([], self.tree(NODE.replace("sec:a", "sec:b"))), 1)


class Repo(unittest.TestCase):
    def test_graph_clean(self):
        self.assertEqual(check.check(Path(__file__).resolve().parents[1]), [])


if __name__ == "__main__":
    unittest.main()
