export OMP_NUM_THREADS := 1
export WEIGHTS := 0

PYTHON ?= python3
CC ?= cc
WARN := -std=c11 -Wall -Wextra -Werror
OPT := -O3 -fno-tree-vectorize
SOURCES := csrc/virieux.c csrc/check.c
HEADERS := csrc/virieux.h csrc/virieux_simd.h csrc/check.h
LIB := build/libev.so
MODES := "-I -B" "-I -O -B" "-I -B -W error"

.NOTPARALLEL:
.PHONY: all check test verify adversarial bench parity sanitize scalar integrity manifest clean

all: $(LIB)

build:
	mkdir -p $@

$(LIB): $(SOURCES) $(HEADERS) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARN) $(OPT) -fPIC -shared $(SOURCES) -o $@

verify: $(LIB)
	$(PYTHON) -I -B verify.py

test: $(LIB)
	$(PYTHON) -I -B -m unittest discover -s tests

adversarial: $(LIB)
	$(PYTHON) -I -B tests/mutations.py
	$(PYTHON) -I -B tests/corruptions.py

bench: $(LIB)
	$(PYTHON) -I -B bench.py

parity: $(LIB)
	@set -eu; for flags in $(MODES); do \
		echo "$(PYTHON) $$flags"; \
		for module in src/elasticerts/*.py; do $(PYTHON) $$flags "$$module"; done; \
		$(PYTHON) $$flags verify.py; \
		$(PYTHON) $$flags -m unittest discover -s tests; \
		$(PYTHON) $$flags tests/mutations.py; \
		$(PYTHON) $$flags tests/corruptions.py; \
		$(PYTHON) $$flags bench.py; \
	done

build/smoke: csrc/smoke.c $(SOURCES) $(HEADERS) | build
	$(CC) $(WARN) $(OPT) $(SOURCES) csrc/smoke.c -o $@

scalar: | build
	$(CC) $(WARN) $(OPT) -DEV_SCALAR_ONLY $(SOURCES) csrc/smoke.c -o build/scalar
	build/scalar

sanitize: | build
	$(CC) $(WARN) -O2 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
		-fno-sanitize-recover=all $(SOURCES) csrc/smoke.c -o build/sanitize
	build/sanitize

manifest: | build
	git ls-files -z -- ':!SHA256SUMS' | xargs -0 sha256sum > build/manifest
	mv build/manifest SHA256SUMS

integrity: | build
	sha256sum -c SHA256SUMS
	@if test -e .git; then \
		git ls-files -z -- ':!SHA256SUMS' | xargs -0 sha256sum > build/manifest; \
		cmp SHA256SUMS build/manifest; \
	fi

check: integrity parity build/smoke scalar
	build/smoke

clean:
	rm -rf build
