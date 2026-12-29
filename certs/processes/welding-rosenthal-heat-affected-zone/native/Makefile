override export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Wconversion -Wshadow -Wstrict-prototypes -Werror -fno-lto
SCALAR := -fno-tree-vectorize -fno-tree-slp-vectorize
AVX2 := -mavx2
AVX512 := -mavx512f -mno-avx512dq -mno-avx512bw -mno-avx512vl
RELEASE := -O3
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie -no-pie
OBJECTS := driver.o scalar.o avx2.o avx512f.o
FIXTURE := build/schedules.txt

.PHONY: check clean $(FIXTURE)
.DELETE_ON_ERROR:

check: build/run build/sanitised/run $(FIXTURE)
	./build/run < $(FIXTURE)
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/sanitised/run < $(FIXTURE)
	$(PYTHON) -I -B -W error mutations.py "$(CC)" "$(STRICT) $(RELEASE)" "$(SCALAR)" "$(AVX2)" "$(AVX512)"
	./build/run --benchmark < $(FIXTURE)

build build/sanitised:
	mkdir -p $@

$(FIXTURE): ../schedules.py | build
	$(PYTHON) -I -B -W error $< > $@

$(addprefix build/,$(OBJECTS) run): OPTIONS := $(RELEASE)
$(addprefix build/sanitised/,$(OBJECTS) run): OPTIONS := $(SAN)
build/run: $(addprefix build/,$(OBJECTS))
build/sanitised/run: $(addprefix build/sanitised/,$(OBJECTS))
build/run build/sanitised/run:
	$(CC) $(OPTIONS) $^ -o $@

$(addprefix build/,$(OBJECTS)): | build
$(addprefix build/sanitised/,$(OBJECTS)): | build/sanitised

build/driver.o build/sanitised/driver.o: driver.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(SCALAR) -c $< -o $@

build/scalar.o build/sanitised/scalar.o: scalar.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(SCALAR) -c $< -o $@

build/avx2.o build/sanitised/avx2.o: vector.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(AVX2) -c $< -o $@

build/avx512f.o build/sanitised/avx512f.o: vector.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(AVX512) -c $< -o $@

clean:
	rm -rf build
