export OMP_NUM_THREADS := 1
PY := python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SRC := native/kernels.c native/verify.c
DEPS := $(SRC) native/kernels.h Makefile
REPLAY := .build/replay.txt

.NOTPARALLEL:
.PHONY: check exact sanitize bench generate clean
check: exact sanitize bench
	$(PY) -I -B corrupt.py
	$(PY) -I -O -B corrupt.py
	$(PY) -I -B -W error corrupt.py

.build:
	mkdir -p $@

.build/waveguide: $(DEPS) | .build
	$(CC) $(STRICT) -O3 $(SRC) -o $@

.build/sanitized: $(DEPS) | .build
	$(CC) $(STRICT) -O1 -g $(SAN) $(SRC) -o $@

generate:
	$(PY) -I -B -W error generate.py

exact: | .build
	sha256sum -c SHA256SUMS
	$(PY) -I -B generate.py --compare
	$(PY) -I -O -B generate.py --compare
	$(PY) -I -B -W error generate.py --compare
	$(PY) -I -B verify.py --export $(REPLAY)
	$(PY) -I -O -B verify.py --export .build/optimized.txt
	$(PY) -I -B -W error verify.py --export .build/strict.txt
	cmp $(REPLAY) .build/optimized.txt
	cmp $(REPLAY) .build/strict.txt

sanitize: exact .build/sanitized
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 .build/sanitized --replay $(REPLAY)

bench: exact .build/waveguide
	.build/waveguide --replay $(REPLAY) --bench

clean:
	rm -rf .build
