export OMP_NUM_THREADS := 1
export LC_ALL := C
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1:print_stacktrace=1

PYTHON := python3
STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic
RELEASE := -O3 -fno-tree-vectorize
SAN := -O1 -g -fno-omit-frame-pointer -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all
SRC := native/engine.c native/verify.c

.PHONY: check regen checksums python native bench clean
.NOTPARALLEL:

check: checksums python native bench
	@echo 'PASS make check'

regen:
	$(PYTHON) -I -B networks.py
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -B drift_generate.py
	sha256sum data/*.jsonl > SHA256SUMS

checksums:
	sha256sum -c SHA256SUMS
	sha256sum data/*.jsonl | cmp - SHA256SUMS

build:
	mkdir -p build

build/engine: $(SRC) native/engine.h Makefile | build
	$(CC) $(STRICT) $(RELEASE) $(SRC) -o $@

build/sanitize: $(SRC) native/engine.h Makefile | build
	$(CC) $(STRICT) $(SAN) $(SRC) -o $@

python: | build
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		$(PYTHON) $$mode networks.py --check; \
		$(PYTHON) $$mode generate.py --check; \
		$(PYTHON) $$mode drift_generate.py --check; \
		$(PYTHON) $$mode verify.py --rows build/rows.txt; \
		$(PYTHON) $$mode drift_verify.py; \
	done

native: python build/engine build/sanitize
	build/engine --check
	build/engine --rows build/rows.txt
	build/sanitize --check
	build/sanitize --rows build/rows.txt
	$(PYTHON) -I -B native/streams.py
	$(PYTHON) -I -O -B native/streams.py
	$(PYTHON) -I -B -W error native/streams.py

bench: build/engine
	build/engine --bench

clean:
	rm -rf build
