override export OMP_NUM_THREADS := 1
override export WEIGHTS := 0

PYTHON := python3
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion -Wshadow \
          -Wstrict-prototypes -Wmissing-prototypes
OPT := -O3
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
       -fno-sanitize-recover=all -fno-pie -no-pie
BASE := -fno-tree-vectorize
BUILD := build
OPT_DIR := $(BUILD)/opt
SAN_DIR := $(BUILD)/san
SWEEP := $(BUILD)/sweep.txt

.NOTPARALLEL:
.PHONY: check proofs regenerate mutations native sanitize native-mutations benchmark clean

check: proofs mutations native sanitize native-mutations benchmark

proofs:
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B generate.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B -W error verify.py
	sha256sum --strict --check SHA256SUMS

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	$(PYTHON) -I -B -W error verify.py

mutations:
	$(PYTHON) -I -B -W error tests/test_proofs.py

$(BUILD) $(OPT_DIR) $(SAN_DIR):
	mkdir -p $@

$(SWEEP): tests/sweeps.py Makefile | $(BUILD)
	$(PYTHON) -I -B -W error $< $@

$(OPT_DIR)/%: FLAGS := $(OPT)
$(SAN_DIR)/%: FLAGS := $(SAN)

$(BUILD)/%/scalar.o: native/dma.c native/dma.h Makefile
	$(CC) $(STRICT) $(FLAGS) $(BASE) -DSIMD=0 -c $< -o $@

$(BUILD)/%/avx2.o: native/dma.c native/dma.h Makefile
	$(CC) $(STRICT) $(FLAGS) -mavx2 -DSIMD=2 -c $< -o $@

$(BUILD)/%/avx512.o: native/dma.c native/dma.h Makefile
	$(CC) $(STRICT) $(FLAGS) -mavx512f -DSIMD=512 -c $< -o $@

$(BUILD)/%/check.o: native/check.c native/dma.h Makefile
	$(CC) $(STRICT) $(FLAGS) $(BASE) -c $< -o $@

$(BUILD)/%/bounds.o: native/bounds.c native/dma.h Makefile
	$(CC) $(STRICT) $(FLAGS) $(BASE) -c $< -o $@

objects := check.o bounds.o scalar.o avx2.o avx512.o
$(addprefix $(OPT_DIR)/,$(objects)): | $(OPT_DIR)
$(addprefix $(SAN_DIR)/,$(objects)): | $(SAN_DIR)

$(OPT_DIR)/dma: $(addprefix $(OPT_DIR)/,$(objects))
	$(CC) $(OPT) $^ -o $@

$(SAN_DIR)/dma: $(addprefix $(SAN_DIR)/,$(objects))
	$(CC) $(SAN) $^ -o $@

native: $(OPT_DIR)/dma $(SWEEP)
	$< check $(SWEEP)

sanitize: $(SAN_DIR)/dma $(SWEEP)
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 $< check $(SWEEP)

native-mutations: native
	$(PYTHON) -I -B -W error tests/native_mutations.py $(CC) $(STRICT) $(OPT)

benchmark: $(OPT_DIR)/dma $(SWEEP)
	$< bench $(SWEEP)

clean:
	rm -rf -- build
