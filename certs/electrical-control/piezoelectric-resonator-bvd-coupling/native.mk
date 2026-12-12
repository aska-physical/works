# Each translation unit gets exactly one ISA target, including sanitised builds.
BVD_CFLAGS := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion \
              -Wshadow -Wstrict-prototypes -Wmissing-prototypes -march=x86-64 -fno-lto
BVD_OPT := -O3
BVD_SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
BVD_DIR := build/native
BVD_SOURCES := native/kernel.c native/bvd.h native.mk
BVD_PARTS := check scalar avx2 avx512f

$(BVD_DIR) $(BVD_DIR)/san:
	mkdir -p $@

$(BVD_DIR)/cases.bin: native/vectors.py | $(BVD_DIR)
	$(PYTHON) -I -B -W error $< $@

# Build rules are shared between optimised and instrumented configurations.
define bvd_rules
$(1)/check.o: native/check.c native/bvd.h native.mk | $(1)
	$$(CC) $(BVD_CFLAGS) $(2) -c $$< -o $$@
$(1)/scalar.o: $(BVD_SOURCES) | $(1)
	$$(CC) $(BVD_CFLAGS) $(2) -fno-tree-vectorize -c $$< -o $$@
$(1)/avx2.o: $(BVD_SOURCES) | $(1)
	$$(CC) $(BVD_CFLAGS) $(2) -mavx2 -DBVD_AVX2 -c $$< -o $$@
$(1)/avx512f.o: $(BVD_SOURCES) | $(1)
	$$(CC) $(BVD_CFLAGS) $(2) -mavx512f -DBVD_AVX512F -c $$< -o $$@
$(1)/check: $$(addprefix $(1)/,$$(addsuffix .o,$$(BVD_PARTS)))
	$$(CC) $(BVD_CFLAGS) $(2) $$^ -o $$@
endef

$(eval $(call bvd_rules,$(BVD_DIR),$(BVD_OPT)))
$(eval $(call bvd_rules,$(BVD_DIR)/san,$(BVD_SAN)))

.PHONY: native-check native-test native-sanitise native-mutations native-benchmark
native-test: $(BVD_DIR)/check $(BVD_DIR)/cases.bin
	$(BVD_DIR)/check $(BVD_DIR)/cases.bin

native-sanitise: $(BVD_DIR)/san/check $(BVD_DIR)/cases.bin
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
		$(BVD_DIR)/san/check $(BVD_DIR)/cases.bin

native-mutations: native-test
	$(PYTHON) -I -B -W error native/mutations.py "$(CC)" "$(BVD_CFLAGS) $(BVD_OPT)"

native-benchmark: native-test
	OMP_NUM_THREADS=1 $(BVD_DIR)/check $(BVD_DIR)/cases.bin --bench

native-check: native-test native-sanitise native-mutations native-benchmark
