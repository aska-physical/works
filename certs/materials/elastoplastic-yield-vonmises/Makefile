export OMP_NUM_THREADS := 1
CC = gcc
PYTHON = python3
STRICT = -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN = -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
SOURCES = $(wildcard native/*.c)
HEADERS = $(wildcard native/*.h)
SCRIPTS = generate identities verify obstructions batches faults

.PHONY: check python-check sanitize bench rows regen clean
.DELETE_ON_ERROR:

check: python-check sanitize bench
	@echo "PASS OMP_NUM_THREADS=$(OMP_NUM_THREADS)"

build:
	mkdir -p build

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

rows: | build
	$(PYTHON) -I -B python/batches.py --stream > build/rows

python-check: rows build/verify
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		for script in $(SCRIPTS); do \
			$(PYTHON) $$flags python/$$script.py; \
		done; \
	done
	sha256sum -c SHA256SUMS

sanitize: rows build/sanitize
	./build/sanitize < build/rows
	$(PYTHON) -I -B -W error python/faults.py --sanitized

bench: rows build/verify
	./build/verify --bench < build/rows

regen:
	$(PYTHON) -I -B python/batches.py --write
	$(PYTHON) -I -B python/generate.py --write

clean:
	rm -rf build
