# build test   configure, build, all suites (kernel/build/release/test.xml); libraries in lib/
# memcheck     suites under valgrind, leaks are errors (build MARCH=sse2 first)
# coverage     kernel/src line coverage >= 95 %, each file >= 90 %
# curved       tests of the Python prototype benchmark/curved (not ctest curved.*), coverage >= 95 %; needs python coverage
# bench        timings -> reports/bench.md
# bench-instr  callgrind counts -> reports/instr.md (build MARCH=sse2 first)
# gates        accuracy gates and benchmarks of CI -> reports/suite.md
# validate     benchmarks at more meshes and degrees -> reports/suite.md (REPORT=1: PDF reports too)
# dist         install to dist/$(DIST), then every gateway against it (gateways.py)
# all          clean build test bench validate
# PRESET release | debug;  MARCH avx2 (AVX2 + FMA) | sse2 | native
PRESET ?= release
MARCH ?= avx2
PY ?= python3
REPORT ?=
DIST ?= peakmom
# pipefail: tee keeps the exit code
SHELL := bash
.SHELLFLAGS := -o pipefail -c
# JUnit file with the full output, for gates/skips.py
JUNIT := --output-junit test.xml --test-output-size-passed 1000000
K := kernel
B := benchmark
R := reports

.PHONY: all clean build test memcheck bench bench-instr gates validate coverage curved dist
all: clean build test bench validate

clean:
	rm -rf $(K)/build $(R) dist
	rm -f lib/peakmom*.so lib/peakmom*.dylib lib/peakmom*.dll lib/peakmom*.mex lib/peakmom.m
	find . -name __pycache__ -type d -prune -exec rm -rf {} +

build:
	cd $(K) && cmake --preset $(PRESET) -DPM_MARCH=$(MARCH) && cmake --build --preset $(PRESET)

test:
	cd $(K) && ctest --preset $(PRESET) $(JUNIT)

memcheck: export VALGRIND_OPTS := --leak-check=full --errors-for-leak-kinds=definite
memcheck:
	ctest --test-dir $(K)/build/$(PRESET) -L memcheck --no-tests=error --output-on-failure -j $$(nproc)

coverage: | $(R)
	cd $(K) && cmake --preset coverage && cmake --build --preset coverage && ctest --preset coverage $(JUNIT)
	$(PY) $(B)/gates/linecov.py $(K)/build/coverage/CMakeFiles/peakmom_core.dir/src 95 90 | tee $(R)/coverage.md

dist:
	rm -rf dist/$(DIST)
	cmake --install $(K)/build/$(PRESET) --prefix dist/$(DIST)
	$(PY) $(B)/gates/gateways.py dist/$(DIST) --cache $(K)/build/$(PRESET)/CMakeCache.txt

curved:
	cd $(B)/curved && $(PY) -m coverage run -m unittest -q && $(PY) -m coverage report --fail-under=95

bench: | $(R)
	$(PY) $(B)/gates/bench.py | tee $(R)/bench.md

bench-instr: | $(R)
	$(PY) $(B)/gates/instr.py | tee $(R)/instr.md

gates:
	$(PY) $(B)/gates/accuracy.py --n 3
	$(PY) $(B)/gates/accuracy.py --n 1 --p 2,3
	$(PY) $(B)/gates/accuracy_curved.py --n 2
	$(PY) $(B)/run.py ci

validate:
	$(PY) $(B)/run.py validate $(if $(REPORT),--report)

$(R):
	mkdir -p $(R)
