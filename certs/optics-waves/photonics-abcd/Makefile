CC = gcc
WARN = -std=c11 -Wall -Wextra -Werror
FAST = -O3
SAN = -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
CFILES = $(sort $(wildcard c/*.c))
HEADERS = $(sort $(wildcard c/*.h))
PY = python3 -I -B -W error
INPUT = data/certificates.txt data/sweep.txt
export TMPDIR = $(CURDIR)/.tmp
export OMP_NUM_THREADS = 1
export CUDA_VISIBLE_DEVICES =
export PYTHONDONTWRITEBYTECODE = 1
export ASAN_OPTIONS = halt_on_error=1:detect_leaks=1
export UBSAN_OPTIONS = halt_on_error=1:print_stacktrace=1

.PHONY: all verify check parity audit benchmark drift generate sums clean
all: build/verify build/verify-san

build .tmp:
	mkdir -p $@

build/verify: $(CFILES) $(HEADERS) Makefile | build .tmp
	$(CC) $(WARN) $(FAST) $(CFILES) -o $@

build/verify-san: $(CFILES) $(HEADERS) Makefile | build .tmp
	$(CC) $(WARN) $(SAN) $(CFILES) -o $@

verify: build/verify
	$(PY) python/verify.py $(INPUT)
	build/verify $(INPUT)

generate:
	$(PY) python/generate.py

parity: all
	$(PY) python/generate.py --check
	$(PY) tests/run.py parity

audit: all
	$(PY) tests/audit.py

benchmark: all
	$(PY) tests/run.py benchmark

drift:
	$(PY) python/drift.py

sums:
	sha256sum -c SHA256SUMS

check: parity hashcheck audit sums

clean:
	rm -rf build .tmp

.PHONY: hashcheck
HASH_SRC = tests/sha256.c c/sha256.c c/core.c
build/hash-test: $(HASH_SRC) $(HEADERS) Makefile | build .tmp
	$(CC) $(WARN) $(FAST) -Ic $(HASH_SRC) -o $@

build/hash-test-san: $(HASH_SRC) $(HEADERS) Makefile | build .tmp
	$(CC) $(WARN) $(SAN) -Ic $(HASH_SRC) -o $@

hashcheck: build/hash-test build/hash-test-san
	$(PY) tests/hashcheck.py
