export OMP_NUM_THREADS := 1
PYTHON ?= python3
WARN := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion -Wshadow -Wstrict-prototypes
OPT := -O3 -fno-tree-vectorize -fno-lto
SAN := -O1 -g -fno-tree-vectorize -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie
PARTS := check.o scalar.o avx2.o avx512f.o

.PHONY: check clean build/input.dat
check: build/input.dat build/sanitised build/release
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitised build/input.dat
	./build/release build/input.dat --bench

build:
	mkdir -p $@

build/input.dat: fixture.py | build
	$(PYTHON) -I -B $< $@
	$(PYTHON) -I -O -B $< --check $@
	$(PYTHON) -I -B -W error $< --check $@

build/release: $(addprefix build/,$(PARTS))
	$(CC) $(WARN) $(OPT) $^ -o $@

build/sanitised: $(addprefix build/san-,$(PARTS))
	$(CC) $(WARN) $(SAN) -no-pie $^ -o $@

build/san-%.o: FLAGS = $(SAN)
build/%.o: FLAGS = $(OPT)
build/scalar.o build/san-scalar.o: ISA = -DLANES=1
build/avx2.o build/san-avx2.o: ISA = -DLANES=4 -mavx2
build/avx512f.o build/san-avx512f.o: ISA = -DLANES=8 -mavx512f

build/check.o build/san-check.o: check.c engine.h Makefile | build
	$(CC) $(WARN) $(FLAGS) -c $< -o $@

build/scalar.o build/avx2.o build/avx512f.o build/san-scalar.o build/san-avx2.o build/san-avx512f.o: kernel.c engine.h Makefile | build
	$(CC) $(WARN) $(FLAGS) $(ISA) -c $< -o $@

clean:
	rm -rf build
