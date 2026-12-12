export OMP_NUM_THREADS := 1
PY = python3 -I -B
STRICT = -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
OPT = $(STRICT) -O3
SAN = $(STRICT) -O1 -g -fno-omit-frame-pointer -fno-pie \
      -fsanitize=address,undefined -fno-sanitize-recover=all

.PHONY: check oracle native test bench regenerate clean

check: oracle native build/rounding build/rounding-san
	build/verify-san build/batch.bin
	build/rounding
	build/rounding-san
	$(PY) -W error tests/reference.py
	$(PY) -W error tests/native.py
	build/verify build/batch.bin --bench

oracle: | build
	python3 -I -B tests/reproduce.py --stage
	python3 -I -O -B tests/reproduce.py --compare
	python3 -I -B -W error tests/reproduce.py --compare

regenerate: | build
	$(PY) -W error tests/reproduce.py --write

build:
	mkdir -p build

build/%.o: native/%.c native/casting.h | build
	$(CC) $(OPT) -c $< -o $@

build/%-san.o: native/%.c native/casting.h | build
	$(CC) $(SAN) -c $< -o $@

build/verify: build/main.o build/kernels.o
	$(CC) $(OPT) $^ -o $@

build/verify-san: build/main-san.o build/kernels-san.o
	$(CC) $(SAN) -no-pie $^ -o $@

build/rounding: tests/rounding.c | build
	$(CC) $(OPT) $< -o $@

build/rounding-san: tests/rounding.c | build
	$(CC) $(SAN) -no-pie $< -o $@

native: build/verify build/verify-san

test: oracle native
	build/verify build/batch.bin
	build/verify-san build/batch.bin

bench: build/verify | build
	$(PY) tests/reproduce.py --stage
	build/verify build/batch.bin --bench

clean:
	rm -rf build
