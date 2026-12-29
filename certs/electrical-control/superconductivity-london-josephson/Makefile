export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON := python3
FLAGS := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SAN := -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
SOURCES := native/engine.c native/verify.c
OPT := build/verify
CHECKED := build/sanitized

.PHONY: check regen integrity python-check native-check sanitize bench clean
.NOTPARALLEL:

check: integrity python-check native-check sanitize bench
	@echo 'All checks passed'

regen:
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B -W error generate_limits.py
	sha256sum data/*.jsonl > SHA256SUMS

integrity:
	sha256sum -c --strict SHA256SUMS
	@sha256sum data/*.jsonl | cmp - SHA256SUMS

python-check: $(OPT)
	@set -eu; temp=$$(mktemp -d); trap 'rm -r -- "$${temp:?}"' EXIT; \
	for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags generate.py --output "$$temp/data"; \
		$(PYTHON) $$flags generate_limits.py --output "$$temp/data"; \
		diff -r data "$$temp/data"; \
		rm -r -- "$${temp:?}/data"; \
		$(PYTHON) $$flags verify.py; \
		$(PYTHON) $$flags verify_limits.py; \
		$(PYTHON) $$flags tests/mutations.py; \
		$(PYTHON) $$flags tests/crosscheck.py $(OPT); \
	done

$(OPT): $(SOURCES) native/engine.h Makefile
	mkdir -p build
	$(CC) $(FLAGS) -O3 $(SOURCES) -o $@

$(CHECKED): $(SOURCES) native/engine.h Makefile
	mkdir -p build
	$(CC) $(FLAGS) $(SAN) $(SOURCES) -o $@

native-check: $(OPT)
	$(OPT) --check
	sh tests/native_faults.sh $(CC) $(FLAGS) -O2

sanitize: $(CHECKED)
	$(CHECKED) --check
	$(PYTHON) -I -B -W error tests/crosscheck.py $(CHECKED)

bench: $(OPT)
	$(OPT) --bench

clean:
	rm -f $(OPT) $(CHECKED)
	@rmdir build 2>/dev/null || true
