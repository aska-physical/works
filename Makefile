export OMP_NUM_THREADS := 1
PYTHON ?= python3
WARN := -std=c11 -Wall -Wextra -Werror -Wpedantic
OPT := -O3 -fno-tree-vectorize -ffp-contract=off
SAN := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -no-pie -ffp-contract=off
SRC := $(wildcard native/*.c)
DEPS := $(SRC) $(wildcard native/*.h native/*.inc)

.PHONY: check python sanitize bench clean
check: python sanitize bench

python:
	cd data && sha256sum -c SHA256SUMS
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags generate.py --check; \
		$(PYTHON) $$flags identities.py; \
		$(PYTHON) $$flags verify.py; \
	done

build:
	mkdir -p $@

build/optics: $(DEPS) Makefile | build
	$(CC) $(WARN) $(OPT) $(SRC) -lm -o $@

build/sanitize: $(DEPS) Makefile | build
	$(CC) $(WARN) $(SAN) $(SRC) -lm -o $@

sanitize: build/sanitize
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ./$<

bench: build/optics
	./$< --bench

clean:
	rm -rf build
