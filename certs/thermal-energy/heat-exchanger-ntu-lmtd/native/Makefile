override export OMP_NUM_THREADS := 1
override export WEIGHTS := 0
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Wconversion -Wshadow -Werror -fno-lto
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all
FAST := -O3 -DMUTATION_TEST -Ibuild
SOURCE := kernel.c exchanger.h evaluate.inc Makefile
MODES := scalar avx2 avx512f

.PHONY: check clean
.DELETE_ON_ERROR:

check: build/sanitised build/optimised build/states.bin
	ASAN_OPTIONS=halt_on_error=1:detect_leaks=1 UBSAN_OPTIONS=halt_on_error=1 build/sanitised < build/states.bin
	build/optimised < build/states.bin

build:
	mkdir -p build

build/states.bin: oracle.py Makefile | build
	python3 -I -B $< > $@
	python3 -I -O -B $< > build/optimised.bin
	python3 -I -B -W error $< > build/strict.bin
	cmp $@ build/optimised.bin
	cmp $@ build/strict.bin

build/mutants.inc: mutate.py evaluate.inc Makefile | build
	python3 -I -B -W error $< > $@

build/%-scalar.o: ISA := -DWIDTH=1 -fno-tree-vectorize
build/%-avx2.o: ISA := -DWIDTH=8 -mavx2
build/%-avx512f.o: ISA := -DWIDTH=16 -mavx512f

build/san-%.o: $(SOURCE) | build
	$(CC) $(STRICT) $(SAN) $(ISA) -DFUNCTION=$* -c $< -o $@

build/fast-%.o: $(SOURCE) build/mutants.inc | build
	$(CC) $(STRICT) $(FAST) $(ISA) -DFUNCTION=$* -DMUTANTS=$*_mutants -c $< -o $@

build/sanitised: check.c exchanger.h Makefile $(addprefix build/san-,$(addsuffix .o,$(MODES)))
	$(CC) $(STRICT) $(SAN) $< $(filter %.o,$^) -o $@

build/optimised: check.c exchanger.h Makefile $(addprefix build/fast-,$(addsuffix .o,$(MODES)))
	$(CC) $(STRICT) $(FAST) $< $(filter %.o,$^) -o $@

clean:
	rm -rf build
