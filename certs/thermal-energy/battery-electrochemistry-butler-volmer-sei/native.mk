# Separate translation units keep the dispatcher and scalar path at baseline.
NATIVE_FLAGS := -std=c11 -pedantic-errors -Wall -Wextra -Wconversion -Wshadow \
                -Werror -fno-tree-vectorize
NATIVE_SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
              -fno-omit-frame-pointer -fno-pie
NATIVE_OBJ := build/check.o build/scalar.o build/avx2.o build/avx512.o
NATIVE_INSTRUMENTED := $(NATIVE_OBJ:.o=-san.o)

$(NATIVE_OBJ): OPT := -O3
$(NATIVE_INSTRUMENTED): OPT := $(NATIVE_SAN)
build/check.o build/check-san.o: native/check.c
build/scalar.o build/scalar-san.o: native/scalar.c
build/avx2.o build/avx2-san.o: ISA := -mavx2
build/avx512.o build/avx512-san.o: ISA := -mavx512f
build/avx2.o build/avx2-san.o build/avx512.o build/avx512-san.o: native/packed.c

$(NATIVE_OBJ) $(NATIVE_INSTRUMENTED): native/cell.h native.mk | build
	$(CC) $(NATIVE_FLAGS) $(OPT) $(ISA) -c $(filter %.c,$^) -o $@

build/check: $(NATIVE_OBJ)
	$(CC) $^ -o $@

build/check-san: $(NATIVE_INSTRUMENTED)
	$(CC) -no-pie -fsanitize=address,undefined $^ -o $@

.PHONY: native-check bench
native-check: data/points.tsv build/check build/check-san
	./build/check $<
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/check-san $<
	python3 -I -B -W error native/mutate.py $(CC) $(NATIVE_FLAGS) -O3
	OMP_NUM_THREADS=1 ./build/check $< --bench

bench: data/points.tsv build/check
	OMP_NUM_THREADS=1 ./build/check $< --bench
