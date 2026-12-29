.DEFAULT_GOAL := check
.NOTPARALLEL:
override export OMP_NUM_THREADS := 1
export LC_ALL := C
WEIGHTS=0
PYTHON ?= python3
PY := $(PYTHON) -I -B -W error
export CC
export STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
export OPT := -O3 -fno-tree-vectorize
export SAN := -O1 -g -fno-omit-frame-pointer -fno-sanitize-recover=all -fsanitize=address,undefined -no-pie
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1:print_stacktrace=1
export AVX2 := -mavx2
export AVX512 := -mavx512f
objects := driver.o scalar.o avx2.o avx512.o
manifest = find . \( -path './build' -o -path './.git' \) -prune -o \
           -type f ! -path './SHA256SUMS' -printf '%P\0' | sort -z | xargs -0 sha256sum

.PHONY: check hashes proof native bench regenerate clean table
check: hashes proof native bench
	@echo "All checks passed. WEIGHTS=$(WEIGHTS)"

build build/opt build/san:
	mkdir -p $@

hashes: | build
	@$(manifest) > build/SHA256SUMS
	cmp SHA256SUMS build/SHA256SUMS
	sha256sum -c --strict SHA256SUMS

proof: | build
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
	    echo "$(PYTHON) $$flags"; \
	    $(PYTHON) $$flags generate.py > build/bending.json; \
	    cmp certificates/bending.json build/bending.json; \
	    $(PYTHON) $$flags oracle.py; \
	    $(PYTHON) $$flags batch.py > build/batch.json; \
	    cmp certificates/batch.json build/batch.json; \
	    $(PYTHON) $$flags tests/proof.py; \
	done

regenerate: | build
	$(PY) generate.py > build/bending.json
	$(PY) batch.py > build/batch.json
	cp build/bending.json build/batch.json certificates/
	$(PY) oracle.py
	@$(manifest) > build/SHA256SUMS
	cp build/SHA256SUMS SHA256SUMS

build/opt/avx2.o build/san/avx2.o: ISA := $(AVX2)
build/opt/avx512.o build/san/avx512.o: ISA := $(AVX512)
build/opt/%.o: native/%.c native/kernels.h Makefile | build/opt
	$(CC) $(STRICT) $(OPT) $(ISA) -c $< -o $@
build/san/%.o: native/%.c native/kernels.h Makefile | build/san
	$(CC) $(STRICT) $(SAN) $(ISA) -c $< -o $@
build/opt/verify: $(addprefix build/opt/,$(objects))
	$(CC) $(OPT) $^ -o $@
build/san/verify: $(addprefix build/san/,$(objects))
	$(CC) $(SAN) $^ -o $@

# A standalone native or bench target must also validate its input.
table: | build
	$(PY) batch.py > build/batch.json
	cmp certificates/batch.json build/batch.json

native: table build/opt/verify build/san/verify
	build/opt/verify build/batch.bin
	build/san/verify build/batch.bin
	$(PY) tests/native.py

bench: table build/opt/verify
	build/opt/verify build/batch.bin --bench

clean:
	$(PY) -c 'import shutil, pathlib; p = pathlib.Path("build"); p.exists() and shutil.rmtree(p)'
