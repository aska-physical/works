override export OMP_NUM_THREADS := 1
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1:print_stacktrace=1
PYTHON ?= python3
STRICT = -std=c11 -Wall -Wextra -Werror -Wpedantic
opt_FLAGS = -O3
san_FLAGS = -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -fno-pie
san_LINK = -no-pie
STRICT_PY = $(PYTHON) -I -B -W error
DRIVERS = build/opt/gear build/san/gear
TABLE = build/table.bin

.NOTPARALLEL:
.PHONY: check exact regenerate native benchmark mutations clean

check: exact native mutations benchmark

exact:
	@mkdir -p build
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		$(PYTHON) $$mode verify.py --tables build; \
		$(PYTHON) $$mode tests/oracle_mutations.py; \
	done
	sha256sum --strict --check SHA256SUMS

regenerate:
	$(STRICT_PY) verify.py --write

$(TABLE) build/edges.bin &: verify.py geometry.py loads.py batch.py SHA256SUMS $(wildcard certificates/*.json)
	@mkdir -p build
	$(STRICT_PY) verify.py --tables build

define binaries
build/$(1)/%.o: native/%.c native/gear.h Makefile
	@mkdir -p $$(@D)
	$$(CC) $$(STRICT) $$($(1)_FLAGS) -fno-tree-vectorize -c $$< -o $$@
build/$(1)/avx2.o: native/vector.c native/gear.h Makefile
	@mkdir -p $$(@D)
	$$(CC) $$(STRICT) $$($(1)_FLAGS) -mavx2 -c $$< -o $$@
build/$(1)/avx512.o: native/vector.c native/gear.h Makefile
	@mkdir -p $$(@D)
	$$(CC) $$(STRICT) $$($(1)_FLAGS) -mavx512f -c $$< -o $$@
build/$(1)/gear: $$(addprefix build/$(1)/,driver.o bounds.o scalar.o avx2.o avx512.o)
	$$(CC) $$($(1)_FLAGS) $$($(1)_LINK) $$^ -o $$@
endef
$(foreach variant,opt san,$(eval $(call binaries,$(variant))))

native: $(TABLE) build/edges.bin $(DRIVERS)
	build/opt/gear verify $(TABLE)
	build/san/gear verify $(TABLE)
	build/opt/gear verify build/edges.bin
	build/san/gear verify build/edges.bin
	$(STRICT_PY) tests/fixtures.py $(TABLE) $(DRIVERS)

mutations: $(TABLE) $(DRIVERS)
	$(STRICT_PY) tests/native_mutations.py $(TABLE) $(MAKE)

benchmark: $(TABLE) build/opt/gear
	build/opt/gear bench $(TABLE)

clean:
	rm -rf build
