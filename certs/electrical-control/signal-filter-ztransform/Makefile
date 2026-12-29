CC ?= cc
PYTHON ?= python3
export OMP_NUM_THREADS := 1
export WEIGHTS := 0
export PYTHONDONTWRITEBYTECODE := 1
CFLAGS := -std=c11 -O3 -Wall -Wextra -Werror -Icsrc
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
NATIVE := csrc/dsp.c tests/native.c
CERT := csrc/cert.c tests/cert.c
SCRIPTS := $(sort $(wildcard src/*.py tests/*.py))
CHECKS := build/libdsp.so build/native build/cert build/scalar
.NOTPARALLEL:
.PHONY: all check test native parity sanitize bench clean data verify integrity manifest

all: build/libdsp.so build/native build/cert

build:
	mkdir -p $@

build/libdsp.so: csrc/dsp.c csrc/cert.c csrc/dsp.h csrc/cert.h | build
	$(CC) $(CFLAGS) -fPIC -shared csrc/dsp.c csrc/cert.c -o $@

build/native: $(NATIVE) csrc/dsp.h | build
	$(CC) $(CFLAGS) $(NATIVE) -o $@

build/cert: $(CERT) csrc/cert.h | build
	$(CC) $(CFLAGS) $(CERT) -o $@

build/scalar: $(NATIVE) csrc/dsp.h | build
	$(CC) $(CFLAGS) -DDSP_SCALAR_ONLY $(NATIVE) -o $@

build/sanitize-native: $(NATIVE) csrc/dsp.h | build
	$(CC) $(CFLAGS) $(SAN) $(NATIVE) -o $@

build/sanitize-cert: $(CERT) csrc/cert.h | build
	$(CC) $(CFLAGS) $(SAN) $(CERT) -o $@

native: $(CHECKS)
	./build/cert
	./build/native
	./build/scalar

sanitize: build/sanitize-native build/sanitize-cert
	./build/sanitize-cert
	./build/sanitize-native

bench: build/native
	./build/native --bench

verify:
	$(PYTHON) -I -B src/verify.py

data:
	$(PYTHON) -I -B src/verify.py --write

test: native
	@set -e; for file in $(SCRIPTS); do $(PYTHON) -I -B "$$file"; done

parity: build/libdsp.so
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		for file in $(SCRIPTS); do echo "$$file"; $(PYTHON) $$flags "$$file"; done; \
	done

manifest: | build
	test -e .git
	git ls-files -z -- ':!SHA256SUMS' > build/filelist
	test -s build/filelist
	LC_ALL=C sort -z build/filelist > build/sorted
	xargs -0 sha256sum < build/sorted > build/manifest
	mv build/manifest SHA256SUMS

integrity: | build
	sha256sum -c SHA256SUMS
	@if test -e .git; then \
		git ls-files -- ':!SHA256SUMS' | LC_ALL=C sort > build/tracked; \
		cut -c67- SHA256SUMS | diff -u build/tracked -; \
	fi

check: native parity sanitize integrity

clean:
	$(RM) build/tracked build/filelist build/sorted build/manifest $(CHECKS) build/sanitize-native build/sanitize-cert
