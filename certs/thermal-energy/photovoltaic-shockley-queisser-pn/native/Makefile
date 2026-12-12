# Invoke from the project root after generating build/vectors.txt.
override export OMP_NUM_THREADS := 1
export CC
COMMON := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion \
          -Wshadow -Wstrict-prototypes -Wmissing-prototypes -Wformat=2 -Wundef \
          -march=x86-64 -fno-lto -I native
export RELEASE := $(COMMON) -O3
SAN := $(COMMON) -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
       -fno-sanitize-recover=all -fno-pie
export SCALAR := -fno-tree-vectorize -fno-tree-slp-vectorize -DEXPECTED_WIDTH=1
export AVX2 := -mavx2 -DEXPECTED_WIDTH=8
export AVX512F := -mavx512f -DEXPECTED_WIDTH=16
OBJECTS := check.o scalar.o avx2.o avx512f.o

.PHONY: check verify bench
check: verify
	@build/check build/vectors.txt --bench

verify: build/check build/check-san build/vectors.txt
	@echo "Optimised kernels"
	@build/check build/vectors.txt
	@echo "Address and undefined behaviour sanitisers"
	@ASAN_OPTIONS=halt_on_error=1:detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 \
	    build/check-san build/vectors.txt
	@sh native/test.sh

bench: build/check build/vectors.txt
	@build/check build/vectors.txt --bench

build/check: $(addprefix build/,$(OBJECTS))
	@$(CC) $(RELEASE) $^ -o $@

build/check-san: $(addprefix build/san-,$(OBJECTS))
	@$(CC) $(SAN) -no-pie $^ -o $@

build/check.o build/san-check.o: native/check.c
build/scalar.o build/san-scalar.o: FLAGS = $(SCALAR)
build/avx2.o build/san-avx2.o: FLAGS = $(AVX2)
build/avx512f.o build/san-avx512f.o: FLAGS = $(AVX512F)
build/scalar.o build/avx2.o build/avx512f.o \
build/san-scalar.o build/san-avx2.o build/san-avx512f.o: native/kernels.c native/lanes.h

$(addprefix build/,$(OBJECTS)) $(addprefix build/san-,$(OBJECTS)): build/%.o: native/pv.h native/Makefile | build
	@$(CC) $(if $(filter san-%,$*),$(SAN),$(RELEASE)) $(FLAGS) -c $(filter %.c,$^) -o $@

build:
	@mkdir -p $@
