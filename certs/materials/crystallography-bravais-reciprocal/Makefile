override export OMP_NUM_THREADS := 1
export LC_ALL := C

PYTHON ?= python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie -no-pie
SOURCES := native/engine.c native/verify.c
HEADERS := native/engine.h native/linear.h

.PHONY: check python native sanitize faults bench regenerate clean
.NOTPARALLEL:

check: python native sanitize faults bench
	@echo 'PASS make check'

python:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -r "$${tmp:?}"' EXIT; \
	for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags verify.py --mutate; \
		$(PYTHON) $$flags generate.py "$$tmp/data"; \
		$(PYTHON) $$flags leakage.py "$$tmp/data"; \
		(cd "$$tmp/data" && sha256sum *.jsonl > SHA256SUMS); \
		diff -r data "$$tmp/data"; \
		rm -r "$$tmp/data"; \
	done
	cd data && sha256sum -c SHA256SUMS

build:
	mkdir -p $@

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(STRICT) $(SAN) $(SOURCES) -o $@

native: build/verify
	./build/verify
	./build/verify --cases data/native.jsonl

sanitize: build/sanitize
	./build/sanitize
	./build/sanitize --cases data/native.jsonl

faults: build/verify
	$(PYTHON) -I -B -W error faults.py $(CC) $(STRICT)

bench: build/verify
	./build/verify --bench

regenerate:
	$(PYTHON) -I -B -W error generate.py data
	$(PYTHON) -I -B -W error leakage.py data
	cd data && sha256sum *.jsonl > SHA256SUMS

clean:
	rm -rf build
