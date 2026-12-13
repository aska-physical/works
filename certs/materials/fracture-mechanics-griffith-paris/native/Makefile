BUILD ?= ../build/native
STRICT = -std=c11 -march=x86-64 -Wall -Wextra -Wpedantic -pedantic-errors \
         -Wconversion -Wshadow -Wstrict-prototypes -Wmissing-prototypes -Werror
SAN = -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
KERNELS = scalar.o avx2.o avx512.o
FAST = $(addprefix $(BUILD)/,$(KERNELS))
CHECKED = $(addprefix $(BUILD)/san/,$(KERNELS))

.PHONY: all sanitize bench
all: $(BUILD)/verify
sanitize: $(BUILD)/sanitised
bench: $(BUILD)/benchmark
	OMP_NUM_THREADS=1 $<

$(BUILD)/verify: $(FAST) $(BUILD)/verify.o
	$(CC) $^ -o $@

$(BUILD)/sanitised: $(CHECKED) $(BUILD)/san/verify.o
	$(CC) $(SAN) -no-pie $^ -o $@

$(BUILD)/benchmark: $(FAST) $(BUILD)/benchmark.o
	$(CC) $^ -o $@

$(BUILD)/scalar.o $(BUILD)/san/scalar.o: ISA = -fno-tree-vectorize
$(BUILD)/avx2.o $(BUILD)/san/avx2.o: ISA = -mavx2
$(BUILD)/avx512.o $(BUILD)/san/avx512.o: ISA = -mavx512f
$(BUILD)/avx2.o $(BUILD)/san/avx2.o $(BUILD)/avx512.o $(BUILD)/san/avx512.o: vector.h

$(BUILD)/%.o: %.c kernel.h Makefile | $(BUILD)
	$(CC) $(STRICT) -O3 $(ISA) -c $< -o $@

$(BUILD)/san/%.o: %.c kernel.h Makefile | $(BUILD)/san
	$(CC) $(STRICT) -O1 -g $(SAN) -fno-pie $(ISA) -c $< -o $@

$(BUILD) $(BUILD)/san:
	mkdir -p $@
