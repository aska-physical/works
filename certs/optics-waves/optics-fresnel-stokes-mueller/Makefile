export OMP_NUM_THREADS := 1
PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
OPT := -O3 -fno-tree-vectorize
SAN := -O1 -g -no-pie -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all
FP := -ffp-contract=off -fexcess-precision=standard
NATIVE := $(wildcard native/*.c)
HEADERS := $(wildcard native/*.h)

.PHONY: check verify native sanitize bench regen clean
check: native sanitize bench

verify: | build
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -O -B generate.py
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error verify.py --vectors build/vectors.txt

native: verify build/optics build/drift
	./build/optics build/vectors.txt 85307
	$(PYTHON) -I -B test_reader.py build/optics
	$(PYTHON) -I -O -B test_reader.py build/optics
	$(PYTHON) -I -B -W error test_reader.py build/optics
	./build/drift

sanitize: verify build/optics-san build/drift-san
	./build/optics-san build/vectors.txt 85307
	$(PYTHON) -I -B -W error test_reader.py build/optics-san
	./build/drift-san

bench: build/optics
	./build/optics --bench

build:
	mkdir -p $@

build/optics: $(NATIVE) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(OPT) $(NATIVE) $(LDFLAGS) -o $@

build/optics-san: $(NATIVE) $(HEADERS) Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $(NATIVE) $(LDFLAGS) -o $@

build/drift: drift.c Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(OPT) $(FP) $< $(LDFLAGS) -lm -o $@

build/drift-san: drift.c Makefile | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $(STRICT) $(SAN) $(FP) $< $(LDFLAGS) -lm -o $@

regen:
	$(PYTHON) -I -B -W error generate.py --write

clean:
	rm -rf build
