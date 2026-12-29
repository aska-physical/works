export OMP_NUM_THREADS := 1
PY := python3 -I -B -W error
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Wconversion -Wshadow -Werror
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie
OBJECTS := driver.o scalar.o avx2.o avx512f.o
OPTIMISED := $(addprefix .build/,$(OBJECTS))
SANITISED := $(addprefix .build/san-,$(OBJECTS))

.PHONY: check verify sanitise mutations clean FORCE
check: sanitise mutations
	.build/verify --bench < .build/vectors

verify: .build/verify .build/vectors
	.build/verify < .build/vectors

sanitise: .build/sanitised .build/vectors
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 .build/sanitised < .build/vectors

mutations: verify
	$(PY) mutations.py $(CC) $(STRICT) -O3

.build:
	mkdir -p $@

.build/vectors: vectors.py SHA256SUMS FORCE | .build
	$(PY) $< > $@.tmp && mv $@.tmp $@
	sha256sum --check --strict SHA256SUMS

$(OPTIMISED): MODE := -O3
$(SANITISED): MODE := $(SAN)
.build/scalar.o .build/san-scalar.o: ISA := -fno-tree-vectorize
.build/avx2.o .build/san-avx2.o: ISA := -mavx2
.build/avx512f.o .build/san-avx512f.o: ISA := -mavx512f

.build/driver.o .build/san-driver.o: driver.c engine.h | .build
	$(CC) $(STRICT) $(MODE) -c $< -o $@

$(filter-out .build/driver.o .build/san-driver.o,$(OPTIMISED) $(SANITISED)): kernel.c engine.h lanes.h | .build
	$(CC) $(STRICT) $(MODE) $(ISA) -c $< -o $@

.build/verify: $(OPTIMISED)
	$(CC) $^ -o $@

.build/sanitised: $(SANITISED)
	$(CC) $(SAN) -no-pie $^ -o $@

clean:
	rm -rf .build
