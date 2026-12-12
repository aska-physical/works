override export OMP_NUM_THREADS := 1
override export WEIGHTS := 0
PYTHON := python3
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion -Wshadow \
          -Wstrict-prototypes -Wmissing-prototypes -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
       -fno-sanitize-recover=all -fno-pie -no-pie
NATIVE := native/verify.c native/kernels.h native/compute.inc Makefile

.NOTPARALLEL:
.PHONY: check proofs mutations regenerate native sanitize bench clean

check: proofs mutations sanitize bench

proofs:
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B generate.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B -W error verify.py
	sha256sum --strict --check SHA256SUMS

mutations:
	$(PYTHON) -I -B -W error mutations.py

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	$(PYTHON) -I -B -W error verify.py
	sha256sum --strict --check SHA256SUMS

build:
	mkdir -p build

build/verify: $(NATIVE) | build
	$(CC) $(STRICT) -O3 $< -o $@

build/verify-san: $(NATIVE) | build
	$(CC) $(STRICT) $(SAN) $< -o $@

native: build/verify
	./build/verify

sanitize: build/verify-san
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/verify-san

bench: build/verify
	./build/verify --bench

clean:
	rm -f build/verify build/verify-san
	@rmdir --ignore-fail-on-non-empty build 2>/dev/null || true
