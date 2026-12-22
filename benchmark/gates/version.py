"""Gate: the version in CMakeLists.txt equals pm_api.f90, CITATION.cff and the handbook title."""
import pathlib
import re
import sys

R = pathlib.Path(__file__).resolve().parents[2]


def find(path, pattern):
    m = re.search(pattern, (R / path).read_text(), re.M)
    if not m:
        sys.exit(f"version: no match in {path}")
    return m.group(1)


v = find("kernel/CMakeLists.txt", r"project\(peakmom VERSION ([0-9.]+)")
api = find("kernel/src/pm_api.f90", r"version\(3\) = \[([0-9, ]+)\]").replace(", ", ".")
cff = find("CITATION.cff", r"^version: ([0-9.]+)")
tex = find("docs/peakmom.tex", r"PEAKMOM ([0-9.]+)\}")  # title: major.minor
bad = [m for m, ok in ((f"pm_api.f90 {api}", api == v), (f"CITATION.cff {cff}", cff == v),
                       (f"handbook {tex}", v.startswith(tex + "."))) if not ok]
sys.exit(f"version: CMake {v} != " + ", ".join(bad) if bad else print("version ok", v))
