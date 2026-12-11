# build test   configure, build, all suites; libraries in lib/
# memcheck     suites under valgrind (build MARCH= first)
# coverage     kernel/src line coverage >= 95 %
# curved       curved prototype tests, coverage >= 95 %
# bench        timings -> reports/bench.md
# bench-instr  callgrind counts -> reports/instr.md (build MARCH= first)
# validate     sphere, layered, PIFA, patch, icosphere -> reports/
# all          clean build test bench validate
# PRESET release | debug;  MARCH auto (AVX2 + FMA if host has them) | empty (SSE2) | -march value
PRESET ?= release
MARCH ?= auto
PY ?= python3
# pipefail: tee keeps the exit code
SHELL := bash
.SHELLFLAGS := -o pipefail -c
K := kernel
B := benchmark
R := reports

.PHONY: all clean build test memcheck bench bench-instr validate coverage curved
all: clean build test bench validate

clean:
	rm -rf $(K)/build $(R)
	rm -f lib/peakmom*.so lib/peakmom*.dylib lib/peakmom*.dll lib/peakmom*.mex
	find . -name __pycache__ -type d -prune -exec rm -rf {} +

build:
	cd $(K) && cmake --preset $(PRESET) -DPM_MARCH=$(MARCH) && cmake --build --preset $(PRESET)

test:
	cd $(K) && ctest --preset $(PRESET)

memcheck:
	ctest --test-dir $(K)/build/$(PRESET) -L memcheck --no-tests=error --output-on-failure -j $$(nproc)

coverage: | $(R)
	cd $(K) && cmake --preset coverage && cmake --build --preset coverage && ctest --preset coverage
	$(PY) $(B)/gates/linecov.py $(K)/build/coverage/CMakeFiles/peakmom_core.dir/src 95 | tee $(R)/coverage.md

curved:
	cd $(B)/curved && $(PY) -m coverage run -m unittest -q && $(PY) -m coverage report --fail-under=95

bench: | $(R)
	$(PY) $(B)/gates/bench.py | tee $(R)/bench.md

bench-instr: | $(R)
	$(PY) $(B)/gates/instr.py | tee $(R)/instr.md

validate: | $(R)
	$(PY) $(B)/sphere/sphere.py --levels 2,3 | tee $(R)/sphere.md
	$(PY) $(B)/sphere/layered.py --levels 2,3 | tee $(R)/layered.md
	$(PY) $(B)/pifa/conformal.py --p 1,2 | tee $(R)/pifa.md
	$(PY) $(B)/patch/inset.py --cell 1,0.5 | tee $(R)/patch.md
	$(PY) $(B)/sphere/icosphere.py --level 2 --p 1,2,3 --form 'L,nK,L|nK' | tee $(R)/icosphere.md

$(R):
	mkdir -p $(R)
