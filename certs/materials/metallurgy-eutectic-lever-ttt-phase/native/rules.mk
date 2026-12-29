NATIVE := .build/native
NATIVE_FLAGS := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wconversion -Wshadow -Wstrict-prototypes
NATIVE_FLAGS += -DTEST_MUTATIONS -I$(NATIVE)
NATIVE_DEPS := native/engine.h native/kernel.inc native/rules.mk $(NATIVE)/mutations.inc
NATIVE_SAN := -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
NATIVE_OBJ := check.o scalar.o avx2.o avx512.o

.PHONY: native-check benchmark
native-check: $(NATIVE)/sanitised $(NATIVE)/verify $(NATIVE)/states.bin
	OMP_NUM_THREADS=1 $(NATIVE)/sanitised $(NATIVE)/states.bin
	OMP_NUM_THREADS=1 $(NATIVE)/verify $(NATIVE)/states.bin

benchmark: $(NATIVE)/verify $(NATIVE)/states.bin
	OMP_NUM_THREADS=1 $(NATIVE)/verify $(NATIVE)/states.bin --benchmark

$(NATIVE)/sanitised: $(addprefix $(NATIVE)/san/,$(NATIVE_OBJ))
	$(CC) $(NATIVE_SAN) -no-pie $^ -o $@

$(NATIVE)/verify: $(addprefix $(NATIVE)/opt/,$(NATIVE_OBJ))
	$(CC) $^ -o $@

$(NATIVE)/%/scalar.o: ISA_FLAGS := -fno-tree-vectorize
$(NATIVE)/%/avx2.o: ISA_FLAGS := -mavx2
$(NATIVE)/%/avx512.o: ISA_FLAGS := -mavx512f

$(NATIVE)/san/%.o: native/%.c $(NATIVE_DEPS) | $(NATIVE)/san
	$(CC) $(NATIVE_FLAGS) $(ISA_FLAGS) -g -O1 $(NATIVE_SAN) -fno-pie -c $< -o $@

$(NATIVE)/opt/%.o: native/%.c $(NATIVE_DEPS) | $(NATIVE)/opt
	$(CC) $(NATIVE_FLAGS) $(ISA_FLAGS) -O3 -c $< -o $@

$(NATIVE)/states.bin: native/fixtures.py | $(NATIVE)
	python3 -I -B -W error $< $@

$(NATIVE)/mutations.inc: native/mutations.py native/kernel.inc | $(NATIVE)
	python3 -I -B -W error $< $@

$(NATIVE) $(NATIVE)/san $(NATIVE)/opt:
	mkdir -p $@
