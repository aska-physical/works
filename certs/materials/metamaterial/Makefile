PY := python3 -I -B -W error
CFLAGS := -std=c11 -Wall -Wextra -Werror
SAN := -O3 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
export TMPDIR := $(CURDIR)/build
export OMP_NUM_THREADS := 1
export CUDA_VISIBLE_DEVICES :=
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1:print_stacktrace=1

.PHONY: all check parity unit mutate bench demo manifest clean
all: build/verify build/sweep

build:
	mkdir -p build

build/verify: c/verify.c $(wildcard c/*.h) | build
	$(CC) $(CFLAGS) -O3 $< -o $@

build/verify-san: c/verify.c $(wildcard c/*.h) | build
	$(CC) $(CFLAGS) $(SAN) $< -o $@

build/sweep: c/sweep.c | build
	$(CC) $(CFLAGS) -O3 $< -o $@

build/sweep-san: c/sweep.c | build
	$(CC) $(CFLAGS) $(SAN) $< -o $@

build/arith-san: tests/arith.c c/rational.h | build
	$(CC) $(CFLAGS) $(SAN) $< -o $@

check: unit parity mutate demo
unit: build/verify
	$(PY) -m unittest discover -s tests

parity: all build/verify-san build/sweep-san
	$(PY) tools/parity.py

mutate: build/verify build/verify-san build/arith-san
	$(PY) tools/audit.py

bench: all
	$(PY) tools/benchmark.py

demo:
	$(PY) tools/binary64.py

manifest:
	sha256sum -c SHA256SUMS

clean:
	rm -rf build
