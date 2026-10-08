# PEAKMOM pipeline: make [all | clean | build | test | memcheck | bench | bench-instr | validate | coverage]
# PRESET selects the CMake preset (release, debug; release-tdm, debug-tdm on Windows).
PRESET ?= release
PY ?= python3
K := kernel
R := reports

.PHONY: all clean build test memcheck bench bench-instr validate coverage
all: clean build test bench validate

clean:
	rm -rf $(K)/build $(K)/build-linux $(R)
	rm -f lib/peakmom*.so lib/peakmom*.dylib lib/peakmom*.dll lib/peakmom*.mex
	find . -name __pycache__ -type d -prune -exec rm -rf {} +

build:
	cd $(K) && cmake --preset $(PRESET) && cmake --build --preset $(PRESET)

test:
	cd $(K) && ctest --preset $(PRESET)

memcheck:
	for t in "test_accuracy_peakmom $(K)/test" test_api_peakmom test_c; do \
	  valgrind -q --error-exitcode=1 $(K)/build/$(PRESET)/bin/$$t > /dev/null || exit 1; done
	@echo "memcheck: clean"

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
