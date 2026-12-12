# Separate translation units keep the scalar baseline free of vectorisation.
BUILD := ../build/native
PYTHON := python3 -I -B -W error
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Wconversion -Wshadow -Werror -fno-lto
FAST := -O3 -DTEST_MUTATIONS -DBENCHMARK
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all
BASIS := kernel.c engine.h equations.inc
export OMP_NUM_THREADS := 1

.DELETE_ON_ERROR:
.PHONY: check clean lanes

check: $(BUILD)/checked $(BUILD)/timed lanes
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 $(BUILD)/checked < $(BUILD)/lanes.bin
	$(BUILD)/timed < $(BUILD)/lanes.bin

$(BUILD):
	mkdir -p $@

lanes: lanes.py | $(BUILD)
	python3 -I -B $< > $(BUILD)/lanes.bin
	python3 -I -O -B $< > $(BUILD)/optimised.bin
	cmp $(BUILD)/lanes.bin $(BUILD)/optimised.bin
	$(PYTHON) $< > $(BUILD)/strict.bin
	cmp $(BUILD)/lanes.bin $(BUILD)/strict.bin

$(BUILD)/mutants.inc: mutate.py equations.inc | $(BUILD)
	$(PYTHON) $< > $@

$(BUILD)/fast-%.o: MODE := $(FAST)
$(BUILD)/san-%.o: MODE := $(SAN)
$(BUILD)/fast-%.o: $(BASIS) Makefile $(BUILD)/mutants.inc | $(BUILD)
	$(CC) $(STRICT) $(MODE) $(ISA) -I$(BUILD) -DFUNCTION=$* -c $< -o $@
$(BUILD)/san-%.o: $(BASIS) Makefile | $(BUILD)
	$(CC) $(STRICT) $(MODE) $(ISA) -DFUNCTION=$* -c $< -o $@

$(BUILD)/%-scalar.o: ISA := -DWIDTH=1 -fno-tree-vectorize
$(BUILD)/%-avx2.o: ISA := -DWIDTH=8 -mavx2
$(BUILD)/%-avx512f.o: ISA := -DWIDTH=16 -mavx512f

$(BUILD)/checked: check.c engine.h Makefile $(addprefix $(BUILD)/san-,scalar.o avx2.o avx512f.o)
	$(CC) $(STRICT) $(SAN) check.c $(filter %.o,$^) -o $@

$(BUILD)/timed: check.c engine.h Makefile $(addprefix $(BUILD)/fast-,scalar.o avx2.o avx512f.o)
	$(CC) $(STRICT) $(FAST) check.c $(filter %.o,$^) -o $@

clean:
	rm -rf ../build/native
