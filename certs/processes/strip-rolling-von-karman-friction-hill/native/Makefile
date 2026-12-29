override export OMP_NUM_THREADS := 1
override export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
override export UBSAN_OPTIONS := halt_on_error=1
PYTHON ?= python3
CC := gcc
MODE ?= opt
BUILD := ../build/$(MODE)
TABLE := ../build/table.bin
UNITS := main domain scalar avx2 avx512
OBJECTS := $(addprefix $(BUILD)/,$(addsuffix .o,$(UNITS)))

opt := -O3
san := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
       -fno-omit-frame-pointer -fno-pie -no-pie
FLAGS := -std=c11 -Wall -Wextra -Werror -Wpedantic -ffp-contract=off \
         -fno-fast-math $($(MODE))
extra_scalar := -fno-tree-vectorize
extra_avx2 := -mavx2
extra_avx512 := -mavx512f -DWIDE

.PHONY: check verify runner bench mutant
check:
	$(MAKE) MODE=opt verify
	$(MAKE) MODE=san verify
	$(MAKE) MODE=opt bench

verify: $(BUILD)/runner $(TABLE)
	$< $(TABLE)
	$(PYTHON) -I -B -W error test.py $(MODE)

bench: $(BUILD)/runner $(TABLE)
	$< $(TABLE) --bench

runner: $(BUILD)/runner

$(BUILD)/runner: $(OBJECTS)
	$(CC) $(FLAGS) $^ -o $@

$(BUILD):
	mkdir -p $@

$(BUILD)/avx2.o $(BUILD)/avx512.o: packed.c engine.h Makefile | $(BUILD)
	$(CC) $(FLAGS) $(extra_$(basename $(notdir $@))) -c $< -o $@

$(BUILD)/%.o: %.c engine.h Makefile | $(BUILD)
	$(CC) $(FLAGS) $(extra_$*) -c $< -o $@

# test.py supplies one changed translation unit. Keep the baseline untouched.
mutant:
	$(CC) $(FLAGS) $(extra_$(UNIT)) -I. -c $(WORK)/changed.c -o $(WORK)/changed.o
	$(CC) $(FLAGS) $(subst $(BUILD)/$(UNIT).o,$(WORK)/changed.o,$(OBJECTS)) -o $(WORK)/runner
