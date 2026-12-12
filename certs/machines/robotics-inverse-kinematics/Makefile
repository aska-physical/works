export OMP_NUM_THREADS := 1
.NOTPARALLEL:
.DELETE_ON_ERROR:

PYTHON ?= python3
STRICT := -std=c11 -O3 -Wall -Wextra -Werror
KERNEL_FLAGS := $(STRICT) -fno-tree-vectorize
KERNEL := csrc/kinematics.c csrc/kinematics.h csrc/lanes.inc
SAN := -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all

.PHONY: all test check parity sanitize bench data sums integrity clean
all: build/libkinematics.so build/libverify.so build/check

build:
	mkdir -p $@

build/libkinematics.so: $(KERNEL) | build
	$(CC) $(KERNEL_FLAGS) -fPIC -shared $< -o $@

build/libverify.so: csrc/verify.c | build
	$(CC) $(STRICT) -fPIC -shared $< -o $@

build/check: $(KERNEL) csrc/check.c | build
	$(CC) $(KERNEL_FLAGS) $< csrc/check.c -o $@

build/check_san: $(KERNEL) csrc/check.c | build
	$(CC) $(KERNEL_FLAGS) $(SAN) $< csrc/check.c -o $@

build/verify_san: csrc/verify.c | build
	$(CC) $(STRICT) $(SAN) -DVERIFY_MAIN $< -o $@

parity: all
	./build/check
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
	    echo "$(PYTHON) $$flags"; \
	    for script in src/*.py tests/*.py; do $(PYTHON) $$flags "$$script"; done; \
	done

sanitize: build/check_san build/verify_san
	./build/check_san
	$(PYTHON) -I -B tests/native.py --exe build/verify_san

test: parity sanitize
check: integrity test

bench: build/libkinematics.so
	$(PYTHON) -I -B tests/batches.py --bench

data:
	$(PYTHON) -I -B src/certificates.py --write

# The manifest cannot hash itself. Include dotfiles and data from the index.
sums:
	git ls-files -z -- ':!SHA256SUMS' | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS

integrity:
	sha256sum --strict -c SHA256SUMS
	@if test -e .git; then \
	    git ls-files -z -- ':!SHA256SUMS' | LC_ALL=C sort -z | xargs -0 sha256sum | cmp - SHA256SUMS; \
	fi

clean:
	rm -rf build
