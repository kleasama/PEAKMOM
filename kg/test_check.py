"""Tests of kg/check.py: each fault class on a small tree, and the real graph."""
import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import check

TEX = r"\label{sec:a}"
SRC = "module m\ncontains\nsubroutine foo()\nend subroutine\nend module\n"
NODE = "- id: a\n  is: x\n  src: [kernel/src/m.f90#foo]\n  doc: [sec:a]\n  tests: [a]\n"


class Tree(unittest.TestCase):
    def setUp(self):
        self.enterContext(contextlib.redirect_stdout(io.StringIO()))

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

    def test_symbol_in_comment(self):
        """A name that only a comment holds is no symbol."""
        self.assertEqual(self.faults(NODE.replace("#foo", "#bar"), src=SRC + "! bar\n"),
                         ["a: src -> missing symbol kernel/src/m.f90#bar"])

    def test_missing_file(self):
        f = self.faults(NODE.replace("m.f90#", "n.f90#"))
        self.assertIn("a: src -> missing file kernel/src/n.f90", f)
        self.assertIn("kernel/src/m.f90: no node names this file", f)

    def test_missing_label(self):
        self.assertEqual(self.faults(NODE.replace("sec:a", "sec:b")),
                         ["a: doc -> missing label sec:b"])

    def test_cite(self):
        src = SRC + "! eq. 8.1, sec:a\n! tab:z\n! by (12.14)\nx = f(1.5)\n"
        self.assertEqual(self.faults(NODE, src=src),
                         ["kernel/src/m.f90:6: number in place of a label",
                          "kernel/src/m.f90:7: missing label tab:z",
                          "kernel/src/m.f90:8: number in place of a label"])

    def test_cite_python(self):
        r = self.tree(NODE)
        (r / "benchmark/x").mkdir(parents=True)
        (r / "benchmark/x/y.py").write_text('"""Table 8.7"""\nx = f(1.5)\n')
        self.assertEqual(check.check(r), ["benchmark/x/y.py:1: number in place of a label"])

    def test_tutorial_numbers(self):
        r = self.tree(NODE)
        page = "// NUMBERS (8.1)=eq:a Section 8.3=sec:a\nref:'handbook (8.1), Section 8.3'\n"
        (r / "docs/tutorial.html").write_text(page + "ref:'(8.2)'\n")
        self.assertEqual(check.check(r), ["docs/tutorial.html: (8.2) not in NUMBERS",
                                          "docs/tutorial.html: missing label eq:a"])
        (r / "docs/tutorial.html").write_text(page)
        aux = r"\newlabel{eq:a}{{8.1}{2}{T}{}{}}" "\n" r"\newlabel{sec:a}{{8.%d}{2}{T}{}{}}" "\n"
        for n, code in (3, 0), (4, 1):
            (r / "m.aux").write_text(aux % n)
            self.assertEqual(check.main(["--aux", str(r / "m.aux")], r), code)

    def test_dangling_edge(self):
        self.assertEqual(self.faults(NODE + "  uses: [b]\n"),
                         ["a: uses -> missing node b"])

    def test_untested(self):
        """A kernel/src node needs a tests edge; a suite of kernel/test needs a node that points at it."""
        self.assertEqual(self.faults(NODE.replace("  tests: [a]\n", "")),
                         ["a: kernel/src node with no test"])
        suite = "- id: t\n  is: y\n  src: [kernel/test/test_m.f90]\n"
        for tests, want in ("[a]", ["t: suite that no node names"]), ("[t]", []):
            r = self.tree(NODE.replace("[a]", tests) + suite)
            (r / "kernel/test").mkdir()
            (r / "kernel/test/test_m.f90").write_text("")
            self.assertEqual(check.check(r), want)

    def test_val(self):
        self.assertEqual(self.faults(NODE + "  val: {n: [1, 2], s: {t: 1e-6}}\n"), [])
        for val, want in (("prose", "is no map"), ("{a: 1, 360}", "has an empty value"),
                          ("{a: [%s]}" % ("x" * 41), "over 40 chars: " + "x" * 41)):
            self.assertEqual(self.faults(NODE + f"  val: {val}\n"), [f"a: val {want}"])

    def test_reuse(self):
        self.assertEqual(self.faults(NODE + "  reuse: true\n"), [])
        self.assertEqual(self.faults(NODE + "  reuse: false\n"), ["a: 'reuse' is true or absent"])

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

    def test_find(self):
        r = self.tree(NODE + "- id: b\n  is: y\n  uses: [a]\n")
        for word in "m.f90", "FOO", "sec:a":
            self.assertEqual(check.find(r, word), ["a: x"])
        self.assertEqual(check.main(["--find", "sec:a"], r), 0)
        self.assertEqual(check.main(["--find", "zzz"], r), 1)

    def test_usage(self):
        for argv in ["--show"], ["a"], ["--show", "a", "b"]:
            self.assertEqual(check.main(argv, self.tree(NODE)), 2)

    def test_main_exit(self):
        self.assertEqual(check.main([], self.tree(NODE)), 0)
        self.assertEqual(check.main([], self.tree(NODE.replace("sec:a", "sec:b"))), 1)


class Repo(unittest.TestCase):
    def test_graph_clean(self):
        self.assertEqual(check.check(Path(__file__).resolve().parents[1]), [])


if __name__ == "__main__":
    unittest.main()
