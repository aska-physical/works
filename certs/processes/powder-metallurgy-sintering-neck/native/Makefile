export OMP_NUM_THREADS := 1

ROOT := ../build/native
FAST := $(ROOT)/fast
SAN := $(ROOT)/san
DATA := ../build/schedules.txt
STRICT := -std=c11 -pedantic-errors -Wall -Wextra -Werror -Wshadow -Wconversion \
          -Wformat=2 -Wstrict-prototypes -Wmissing-prototypes
RELEASE := $(STRICT) -O3
INSTRUMENT := $(STRICT) -O1 -g -fno-omit-frame-pointer -fno-pie \
              -fsanitize=address,undefined -fno-sanitize-recover=all
OBJECTS := check.o scalar.o avx2.o avx512f.o

.PHONY: check clean
check: $(FAST)/check $(SAN)/check $(DATA)
	$(FAST)/check verify $(DATA)
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 $(SAN)/check verify $(DATA)
	python3 -I -B -W error mutations.py $(FAST) $(DATA) $(CC) $(RELEASE)
	$(FAST)/check bench $(DATA)

$(FAST) $(SAN):
	mkdir -p $@

$(FAST)/check: $(addprefix $(FAST)/,$(OBJECTS))
	$(CC) $^ -o $@

$(SAN)/check: $(addprefix $(SAN)/,$(OBJECTS))
	$(CC) -fsanitize=address,undefined -no-pie $^ -o $@

$(FAST)/%.o: FLAGS := $(RELEASE)
$(SAN)/%.o: FLAGS := $(INSTRUMENT)

$(addprefix $(FAST)/,$(OBJECTS)): | $(FAST)
$(addprefix $(SAN)/,$(OBJECTS)): | $(SAN)
$(ROOT)/%/check.o: check.c engine.h Makefile
	$(CC) $(FLAGS) -c $< -o $@
$(ROOT)/%/scalar.o: scalar.c engine.h Makefile
	$(CC) $(FLAGS) -fno-tree-vectorize -c $< -o $@
$(ROOT)/%/avx2.o: simd.c engine.h Makefile
	$(CC) $(FLAGS) -mavx2 -c $< -o $@
$(ROOT)/%/avx512f.o: simd.c engine.h Makefile
	$(CC) $(FLAGS) -mavx512f -c $< -o $@

clean:
	rm -rf -- ../build/native
