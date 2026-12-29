export OMP_NUM_THREADS := 1
PYTHON := python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SANITIZE := -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
SOURCES := native/engine.c native/verify.c
HEADERS := native/engine.h
RUN_SAN := ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1

.PHONY: check python native sanitize bench regen clean

check: native sanitize
	./build/verify build/native.txt --bench

python:
	sha256sum --check SHA256SUMS
	$(PYTHON) -I -B make_data.py
	$(PYTHON) -I -B verify.py --export
	$(PYTHON) -I -O -B make_data.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error make_data.py
	$(PYTHON) -I -B -W error verify.py

build:
	mkdir -p build

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SANITIZE) $(SOURCES) -o $@

native: python build/verify
	./build/verify build/native.txt
	$(PYTHON) -I -B test_native.py build/verify
	$(PYTHON) -I -O -B test_native.py build/verify
	$(PYTHON) -I -B -W error test_native.py build/verify

sanitize: python build/sanitize
	$(RUN_SAN) ./build/sanitize build/native.txt
	$(RUN_SAN) $(PYTHON) -I -B -W error test_native.py build/sanitize

bench: python build/verify
	./build/verify build/native.txt --bench

regen:
	$(PYTHON) -I -B -W error make_data.py --write

clean:
	$(PYTHON) -I -B -c 'from pathlib import Path; [Path("build", name).unlink(missing_ok=True) for name in ("native.txt", "verify", "sanitize")]'
