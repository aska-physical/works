export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON ?= python3
CC ?= cc
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
SOURCES := native/engine.c native/verify.c
DEPS := $(SOURCES) native/engine.h Makefile
SAN := -O1 -g -fno-omit-frame-pointer -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all

.PHONY: check python native sanitize bench mutants regen clean

check: python native sanitize mutants
	@echo 'check PASS'

python:
	sha256sum --strict -c SHA256SUMS
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		for script in verify_kernel.py verify_optics.py verify_drift.py tests/reproduce.py; do \
			$(PYTHON) $$mode "$$script"; \
		done; \
	done

build:
	mkdir -p build

build/verifier: $(DEPS) | build
	$(CC) $(STRICT) -O3 -fno-tree-vectorize $(SOURCES) -o $@

build/sanitize: $(DEPS) | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

native: build/verifier
	./build/verifier

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitize

mutants:
	$(PYTHON) -I -B -W error tests/reproduce.py $(CC) $(STRICT) -O1

bench: build/verifier
	./build/verifier --bench

regen:
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B -W error generate_drift.py
	sha256sum data/*.jsonl > SHA256SUMS

clean:
	@set -e; for f in build/verifier build/sanitize; do \
		if test -f "$$f"; then unlink "$$f"; fi; \
	done
