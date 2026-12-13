# SPDX-License-Identifier: Apache-2.0
# The including makefile supplies build/ and build/grid.txt.
NATIVE_FLAGS := -std=c11 -Wall -Wextra -Werror -Wconversion -Wshadow -Wstrict-prototypes -pedantic-errors
NATIVE_OPT := -O3
NATIVE_SAN := -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -fno-pie
NATIVE_PARTS := check scalar avx2 avx512f
NATIVE_OBJS := $(addprefix build/,$(addsuffix .o,$(NATIVE_PARTS)))
NATIVE_SAFE := $(NATIVE_OBJS:.o=.san.o)

build/scalar.o build/scalar.san.o: ISA := -fno-tree-vectorize
build/avx2.o build/avx2.san.o: ISA := -mavx2
build/avx512f.o build/avx512f.san.o: ISA := -mavx512f

build/%.o: native/%.c native/chatter.h native/build.mk | build
	$(CC) $(NATIVE_FLAGS) $(NATIVE_OPT) $(ISA) -c $< -o $@

build/%.san.o: native/%.c native/chatter.h native/build.mk | build
	$(CC) $(NATIVE_FLAGS) $(NATIVE_SAN) $(ISA) -c $< -o $@

build/check: $(NATIVE_OBJS)
	$(CC) $^ -o $@

build/check.san: $(NATIVE_SAFE)
	$(CC) $(NATIVE_SAN) -no-pie $^ -o $@

.PHONY: native-check native-mutations benchmark
native-check: build/check build/check.san build/grid.txt
	build/check build/grid.txt
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 build/check.san build/grid.txt

native-mutations: native-check
	python3 -I -B -W error native/mutate.py $(CC) $(NATIVE_FLAGS) $(NATIVE_OPT)

benchmark: build/check build/grid.txt
	OMP_NUM_THREADS=1 build/check build/grid.txt --bench
