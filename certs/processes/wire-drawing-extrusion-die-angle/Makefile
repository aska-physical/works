.DEFAULT_GOAL := check
.DELETE_ON_ERROR:
.NOTPARALLEL:
override export OMP_NUM_THREADS := 1
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1
PYTHON ?= python3
RUN := $(PYTHON) -I -B -W error
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-lto
SCALAR := -fno-tree-vectorize -fno-tree-slp-vectorize
AVX2 := -mavx2
AVX512 := -mavx512f -mno-avx512dq -mno-avx512bw -mno-avx512vl
RELEASE := -O3
SAN := -O1 -g -fno-pie -no-pie -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all
OBJECTS := main.o scalar.o avx2.o avx512.o
CERTS := batch limits mechanics
SOURCES := .gitignore LICENSE Makefile PROOFS.md README.md $(sort $(wildcard *.py native/*.c native/*.h native/*.py))
PROOFS := $(addprefix certificates/,$(addsuffix .json,$(CERTS)))

.PHONY: check exact native bench regenerate clean table
check: exact native
	@echo "All checks passed (OMP_NUM_THREADS=$(OMP_NUM_THREADS))"

build build/opt build/san:
	mkdir -p $@

# Verification never updates the published files.
exact: | build
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		for name in $(CERTS); do \
			set --; if test "$$name" = batch; then set -- build/table.bin; fi; \
			$(PYTHON) $$mode $$name.py "$$@" > build/$$name.json; \
			cmp build/$$name.json certificates/$$name.json; \
			$(PYTHON) $$mode verify_$$name.py; \
		done; \
		$(PYTHON) $$mode tests.py; \
		sha256sum $(SOURCES) $(PROOFS) > build/SHA256SUMS; \
		cmp build/SHA256SUMS SHA256SUMS; \
	done
	sha256sum --strict --check SHA256SUMS

regenerate: | build
	@set -eu; mkdir -p certificates; for name in $(CERTS); do \
		set --; if test "$$name" = batch; then set -- build/table.bin; fi; \
		$(RUN) $$name.py "$$@" > build/$$name.json; \
		$(RUN) verify_$$name.py build/$$name.json; \
		cp build/$$name.json certificates/$$name.json; \
	done
	sha256sum $(SOURCES) $(PROOFS) > SHA256SUMS

table: | build
	$(RUN) batch.py build/table.bin > build/batch.json
	cmp build/batch.json certificates/batch.json
	$(RUN) verify_batch.py

$(addprefix build/opt/,$(OBJECTS) check): FLAGS := $(STRICT) $(RELEASE)
$(addprefix build/san/,$(OBJECTS) check): FLAGS := $(STRICT) $(SAN)
$(addprefix build/opt/,$(OBJECTS)): | build/opt
$(addprefix build/san/,$(OBJECTS)): | build/san
build/opt/check: $(addprefix build/opt/,$(OBJECTS))
build/san/check: $(addprefix build/san/,$(OBJECTS))
build/opt/check build/san/check:
	$(CC) $(FLAGS) $^ -o $@
build/opt/main.o build/san/main.o: native/main.c native/kernel.h Makefile
	$(CC) $(FLAGS) -c $< -o $@
build/opt/scalar.o build/san/scalar.o: native/scalar.c native/kernel.h Makefile
	$(CC) $(FLAGS) $(SCALAR) -c $< -o $@
build/opt/avx2.o build/san/avx2.o: native/vector.c native/kernel.h Makefile
	$(CC) $(FLAGS) $(AVX2) -c $< -o $@
build/opt/avx512.o build/san/avx512.o: native/vector.c native/kernel.h Makefile
	$(CC) $(FLAGS) $(AVX512) -c $< -o $@

bench: table build/opt/check
	build/opt/check build/table.bin --bench

native: table build/opt/check build/san/check
	build/opt/check build/table.bin
	build/san/check build/table.bin
	$(RUN) native/faults.py build/opt "$(CC)" "$(STRICT) $(RELEASE)" "$(SCALAR)" "$(AVX2)" "$(AVX512)"
	$(RUN) native/faults.py build/san "$(CC)" "$(STRICT) $(SAN)" "$(SCALAR)" "$(AVX2)" "$(AVX512)"
	build/opt/check build/table.bin --bench

clean:
	rm -rf build
