# make [all | clean | build | test | memcheck | bench | bench-instr | validate | coverage]
# PRESET: release, debug; release-tdm, debug-tdm (Windows, PEAKMOM_TDM).
# MARCH: auto (AVX2 + FMA if the host has it), empty (SSE2: memcheck, bench-instr), or -march.
PRESET ?= release
MARCH ?= auto
PY ?= python3
# piped recipe fails when its command fails (coverage gate)
SHELL := bash
.SHELLFLAGS := -o pipefail -c
K := kernel
R := reports

.PHONY: all clean build test memcheck bench bench-instr validate coverage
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

bench: | $(R)
	$(PY) $(K)/validation/bench.py | tee $(R)/bench.md

bench-instr: | $(R)
	$(PY) $(K)/validation/instr.py | tee $(R)/instr.md

validate: | $(R)
	$(PY) $(K)/validation/sphere.py | tee $(R)/sphere.md
	$(PY) $(K)/validation/dielectric_sphere.py | tee $(R)/dielectric_sphere.md
	$(PY) $(K)/validation/emcc.py --csv $(R) | tee $(R)/emcc.md

coverage: | $(R)
	cd $(K) && cmake --preset coverage && cmake --build --preset coverage && ctest --preset coverage
	$(PY) $(K)/validation/linecov.py $(K)/build/coverage/CMakeFiles/peakmom_core.dir/src 95 | tee $(R)/coverage.md

$(R):
	mkdir -p $(R)
