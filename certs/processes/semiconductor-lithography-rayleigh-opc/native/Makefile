export OMP_NUM_THREADS := 1
WARN := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion -Wshadow \
        -Wstrict-prototypes -Wmissing-prototypes -Wformat=2 -Wcast-align
BASE := $(WARN) -march=x86-64 -fno-lto
SAN := -O1 -g -fno-omit-frame-pointer -fno-pie -fsanitize=address,undefined \
       -fno-sanitize-recover=all
FLAGS_scalar := -DLANES=1 -fno-tree-vectorize -fno-tree-slp-vectorize
FLAGS_avx2 := -DLANES=8 -mavx2
FLAGS_avx512f := -DLANES=16 -mavx512f
DRIVERS := check reference
ENGINES := scalar avx2 avx512f
OBJECTS := $(addsuffix .o,$(DRIVERS) $(ENGINES))

.PHONY: check clean mutations
check: build/check build/san/check
	./build/check
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./build/san/check
	$(MAKE) mutations
	./build/check --bench

RELEASE := $(addprefix build/,$(OBJECTS))
SANITISED := $(addprefix build/san/,$(OBJECTS))
$(RELEASE) build/check: OPT := -O3
$(SANITISED) build/san/check: OPT := $(SAN)
build/san/check: LINK := -no-pie
build/check: $(RELEASE)
build/san/check: $(SANITISED)
build/check build/san/check:
	$(CC) $(BASE) $(OPT) $(LINK) $^ -o $@

build/check.o build/san/check.o: check.c reference.h
build/reference.o build/san/reference.o: reference.c reference.h
$(filter-out %/check.o %/reference.o,$(RELEASE) $(SANITISED)): kernel.c lanes.h
$(RELEASE) $(SANITISED): engine.h Makefile
	@mkdir -p $(@D)
	$(CC) $(BASE) $(OPT) $(FLAGS_$(basename $(@F))) -c $(filter %.c,$^) -o $@

mutations: build/check
	@CC="$(CC)" BASE="$(BASE) -O3" SCALAR="$(FLAGS_scalar)" \
	 AVX2="$(FLAGS_avx2)" AVX512F="$(FLAGS_avx512f)" sh mutations.sh

clean:
	$(RM) -r build
