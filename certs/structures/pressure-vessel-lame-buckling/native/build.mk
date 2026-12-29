NATIVE_FLAGS := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion \
    -Wshadow -Wformat=2 -Wstrict-prototypes -Wmissing-prototypes -Wundef \
    -fno-tree-vectorize -fno-lto
FAST_FLAGS := $(NATIVE_FLAGS) -O3
SAN_FLAGS := $(NATIVE_FLAGS) -O1 -g -fno-pie -fno-omit-frame-pointer \
    -fsanitize=address,undefined -fno-sanitize-recover=all

NATIVE_OBJECTS := build/check.o build/scalar.o build/avx2.o build/avx512f.o
SAN_OBJECTS := $(NATIVE_OBJECTS:.o=.san.o)

$(NATIVE_OBJECTS) $(SAN_OBJECTS): native/kernels.h native/build.mk | build
build/avx2.o build/avx2.san.o: ISA := -mavx2
build/avx512f.o build/avx512f.san.o: ISA := -mavx512f

build/avx2.o build/avx512f.o: native/vector.c
	$(CC) $(FAST_FLAGS) $(ISA) -c $< -o $@
build/avx2.san.o build/avx512f.san.o: native/vector.c
	$(CC) $(SAN_FLAGS) $(ISA) -c $< -o $@
build/%.o: native/%.c
	$(CC) $(FAST_FLAGS) -c $< -o $@
build/%.san.o: native/%.c
	$(CC) $(SAN_FLAGS) -c $< -o $@

build/engine: $(NATIVE_OBJECTS)
	$(CC) $^ -o $@
build/engine-san: $(SAN_OBJECTS)
	$(CC) $(SAN_FLAGS) -no-pie $^ -o $@

.PHONY: native-check benchmark
native-check: build/engine build/engine-san build/cases.txt
	OMP_NUM_THREADS=1 build/engine check < build/cases.txt
	OMP_NUM_THREADS=1 ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 \
	    UBSAN_OPTIONS=halt_on_error=1 build/engine-san check < build/cases.txt
	OMP_NUM_THREADS=1 $(PYTHON) -I -B -W error native/mutate.py $(CC) $(FAST_FLAGS)

benchmark: build/engine build/cases.txt
	OMP_NUM_THREADS=1 build/engine benchmark < build/cases.txt
