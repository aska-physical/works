CC = gcc
FLAGS = -std=c11 -Wall -Wextra -Werror -Ic
OPT = -O3
SAN = -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie
PY = python3 -I -B -W error
export OMP_NUM_THREADS = 1
export CUDA_VISIBLE_DEVICES =
export TMPDIR := $(CURDIR)/build
export ASAN_OPTIONS = detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS = halt_on_error=1:print_stacktrace=1

CORE = records exact motors linkages singular
VERIFIER = $(CORE) check sha verify
BINS = verify kernel record_probe numbers

.PHONY: all check test audit bench clean manifest check-manifest
all: build/opt/verify build/opt/kernel
check: $(addprefix build/opt/,$(BINS)) $(addprefix build/san/,$(BINS))
	$(PY) tests/check.py
test audit: check
	$(PY) tests/mutate.py
bench: build/opt/kernel
	$(PY) tests/check.py --bench

build/opt/%: MODE = $(OPT)
build/san/%: MODE = $(SAN)
build/opt build/san:
	mkdir -p $@

define build_rules
build/$(1)/%.o: c/%.c c/exact.h c/records.h c/sha.h | build/$(1)
	$$(CC) $$(FLAGS) $$(MODE) -c $$< -o $$@
build/$(1)/verify: $$(addprefix build/$(1)/,$$(addsuffix .o,$$(VERIFIER)))
	$$(CC) $$(FLAGS) $$(MODE) $$^ -o $$@
build/$(1)/kernel: c/kernel.c | build/$(1)
	$$(CC) $$(FLAGS) $$(MODE) $$< -o $$@
build/$(1)/numbers: tests/numbers.c build/$(1)/exact.o build/$(1)/check.o
	$$(CC) $$(FLAGS) $$(MODE) $$^ -o $$@
build/$(1)/record_probe: tests/record_probe.c $$(addprefix build/$(1)/,$$(addsuffix .o,$$(CORE)))
	$$(CC) $$(FLAGS) $$(MODE) $$^ -o $$@
endef
$(foreach mode,opt san,$(eval $(call build_rules,$(mode))))

manifest:
	git ls-files -z -- . ':!SHA256SUMS' | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS
check-manifest:
	sha256sum -c SHA256SUMS
clean:
	rm -rf build
