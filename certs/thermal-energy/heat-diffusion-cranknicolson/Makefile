CC ?= cc
PYTHON ?= python3
export OMP_NUM_THREADS := 1
export WEIGHTS := 0
export PYTHONDONTWRITEBYTECODE := 1
WARN := -std=c11 -Wall -Wextra -Werror -pedantic
FAST := $(WARN) -O3
SAN := $(WARN) -O1 -g -fno-omit-frame-pointer -fno-sanitize-recover=all -fsanitize=address,undefined
KERNEL := csrc/heat.c csrc/heat.h
BIN := build/libheat.so build/verify build/selftest
PY := $(PYTHON) -I -B
.NOTPARALLEL:
.DELETE_ON_ERROR:
.PHONY: all check test native r4 run-mode sanitize bench verify witnesses mutations corrupt integrity clean

all: $(BIN)

build:
	mkdir -p $@

build/libheat.so: $(KERNEL) | build
	$(CC) $(FAST) -fPIC -shared csrc/heat.c -o $@

build/verify: csrc/verify.c | build
	$(CC) $(FAST) $< -o $@

build/selftest: csrc/selftest.c $(KERNEL) | build
	$(CC) $(FAST) $< csrc/heat.c -o $@

build/portable: csrc/selftest.c $(KERNEL) | build
	$(CC) $(FAST) -DHEAT_NO_SIMD $< csrc/heat.c -o $@

build/bench: csrc/bench.c $(KERNEL) | build
	$(CC) $(FAST) $< csrc/heat.c -o $@

build/san-selftest: csrc/selftest.c $(KERNEL) | build
	$(CC) $(SAN) $< csrc/heat.c -o $@

build/san-verify: csrc/verify.c | build
	$(CC) $(SAN) $< -o $@

native: $(BIN) build/portable
	./build/verify data/steps.txt
	./build/selftest
	./build/portable

verify: build/verify
	$(PY) src/records.py
	./build/verify data/steps.txt

test: $(BIN)
	$(PY) -m unittest discover -s tests

witnesses:
	$(PY) src/witnesses.py

mutations:
	$(PY) tests/mutations.py

corrupt: build/verify
	$(PY) tests/corrupt.py

run-mode: $(BIN)
	@set -e; for script in src/*.py tests/*.py; do \
		echo "$(PY) $$script"; $(PY) "$$script"; \
	done

r4: $(BIN)
	$(MAKE) --no-print-directory run-mode PY="$(PYTHON) -I -B"
	$(MAKE) --no-print-directory run-mode PY="$(PYTHON) -I -O -B"
	$(MAKE) --no-print-directory run-mode PY="$(PYTHON) -I -B -W error"

sanitize: build/san-selftest build/san-verify
	./build/san-selftest
	./build/san-verify data/steps.txt
	$(PY) tests/corrupt.py --verifier build/san-verify

bench: build/bench
	./build/bench

integrity: | build
	sha256sum -c SHA256SUMS
	@if test -e .git; then \
		git ls-files -- ':!SHA256SUMS' > build/tracked && \
		cut -c67- SHA256SUMS | diff -u build/tracked -; \
	fi

check: integrity native r4 sanitize

clean:
	rm -rf build
