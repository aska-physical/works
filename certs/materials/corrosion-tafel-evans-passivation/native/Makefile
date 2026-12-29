override export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wshadow -Wconversion \
          -Wstrict-prototypes -Wmissing-prototypes -fno-lto
SCALAR := -fno-tree-vectorize -fno-tree-slp-vectorize
AVX2 := -mavx2
AVX512 := -mavx512f -mno-avx512dq -mno-avx512bw -mno-avx512vl -mno-avx512cd
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
       -fno-omit-frame-pointer -fno-pie
RELEASE := -O3
PARTS := verify.o scalar.o avx2.o avx512f.o
FIXTURE := build/designs.txt
.DELETE_ON_ERROR:
.PHONY: check clean $(FIXTURE)

check: build/audit build/sanitised/audit $(FIXTURE)
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
	    ./build/sanitised/audit < $(FIXTURE)
	./build/audit < $(FIXTURE)
	$(PYTHON) -I -B -W error rejection.py
	$(PYTHON) -I -B -W error mutations.py "$(CC)" "$(STRICT) $(RELEASE)" \
	    "$(SCALAR)" "$(AVX2)" "$(AVX512)"
	./build/audit --benchmark < $(FIXTURE)

build build/sanitised:
	mkdir -p $@

$(FIXTURE): ../native_oracle.py | build
	$(PYTHON) -I -B -W error $< --emit > $@

build/audit: $(addprefix build/,$(PARTS))
	$(CC) $(RELEASE) $^ -o $@

build/sanitised/audit: $(addprefix build/sanitised/,$(PARTS))
	$(CC) $(SAN) -no-pie $^ -o $@

$(addprefix build/,$(PARTS)): OPTIONS := $(RELEASE)
$(addprefix build/sanitised/,$(PARTS)): OPTIONS := $(SAN)
$(addprefix build/,$(PARTS)): | build
$(addprefix build/sanitised/,$(PARTS)): | build/sanitised

build/verify.o build/sanitised/verify.o: verify.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(SCALAR) -c $< -o $@

build/scalar.o build/sanitised/scalar.o: scalar.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(SCALAR) -c $< -o $@

build/avx2.o build/sanitised/avx2.o: vector.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(AVX2) -c $< -o $@

build/avx512f.o build/sanitised/avx512f.o: vector.c kernel.h Makefile
	$(CC) $(STRICT) $(OPTIONS) $(AVX512) -c $< -o $@

clean:
	rm -rf build
