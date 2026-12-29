.NOTPARALLEL:
export OMP_NUM_THREADS := 1
export PYTHONDONTWRITEBYTECODE := 1
PYTHON ?= python3
FLAGS := -std=c11 -O3 -Wall -Wextra -Werror -Wpedantic
SAN := -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie
NATIVE := csrc/beam.c csrc/main.c
DEPS := $(NATIVE) csrc/beam.h Makefile
DATA := data/certificates.jsonl

.PHONY: all check test r4 verify regenerate mutations corruptions portable sanitize bench hashes manifest clean

all: build/beam

build:
	mkdir -p $@

build/beam: $(DEPS) | build
	$(CC) $(CPPFLAGS) $(FLAGS) $(NATIVE) -o $@

build/beam-scalar: $(DEPS) | build
	$(CC) $(CPPFLAGS) $(FLAGS) -DBEAM_SCALAR_ONLY $(NATIVE) -o $@

build/beam-san: $(DEPS) | build
	$(CC) $(CPPFLAGS) $(FLAGS) $(SAN) $(NATIVE) -o $@

verify:
	$(PYTHON) -I -B src/certificates.py

regenerate: | build
	$(PYTHON) -I -B src/certificates.py --emit > build/certificates.jsonl
	mv build/certificates.jsonl $(DATA)

test: build/beam verify
	./build/beam selftest
	$(PYTHON) -I -B -m unittest discover -s tests

mutations:
	$(PYTHON) -I -B tests/mutations.py

corruptions:
	$(PYTHON) -I -B tests/corruptions.py

r4: build/beam
	./build/beam selftest
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		for script in src/*.py tests/*.py; do \
			$(PYTHON) $$flags "$$script"; \
		done; \
	done

portable: build/beam-scalar
	./build/beam-scalar selftest
	$(PYTHON) -I -B -W error tests/test_native.py build/beam-scalar

sanitize: build/beam-san
	./build/beam-san selftest
	$(PYTHON) -I -B -W error tests/test_native.py build/beam-san

bench: build/beam
	./build/beam bench

manifest: | build
	git ls-files -z -- . ':!SHA256SUMS' > build/tracked
	xargs -0 sha256sum < build/tracked > build/SHA256SUMS
	mv build/SHA256SUMS SHA256SUMS

hashes:
	sha256sum --check --strict SHA256SUMS

check: hashes r4 portable sanitize

clean:
	rm -rf build
