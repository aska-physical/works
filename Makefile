export OMP_NUM_THREADS := 1
export LC_ALL := C
.NOTPARALLEL:
.PHONY: check integrity python-check native-check sanitize bench regenerate seal clean

CFLAGS_STRICT := -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
SANITIZERS := -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
              -fno-sanitize-recover=all -fno-pie -no-pie
SOURCES := native/kernels.c native/verify.c
HEADERS := native/filters.h native/simd.h
DATA := control filter float native rts
PUBLIC := .gitignore LICENSE Makefile README.md $(sort $(wildcard *.py native/*.c native/*.h data/*.jsonl))

check: integrity python-check native-check sanitize
	@echo "PASS"

build:
	mkdir -p $@

build/verify: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CFLAGS_STRICT) -O3 $(SOURCES) -o $@

build/sanitize: $(SOURCES) $(HEADERS) Makefile | build
	$(CC) $(CFLAGS_STRICT) $(SANITIZERS) $(SOURCES) -o $@

integrity:
	sha256sum --check --strict SHA256SUMS
	@sha256sum $(PUBLIC) | cmp - SHA256SUMS

# Generation never imports a verifier. During checks, only write scratch copies.
define generate
	for kind in $(DATA); do \
	    case "$$kind" in \
	        filter|rts) python3 $(1) generate_filter.py "$$kind" ;; \
	        *) python3 $(1) "generate_$$kind.py" ;; \
	    esac > "build/$$kind.out"; \
	    $(2) "build/$$kind.out" "data/$$kind.jsonl"; \
	done
endef

python-check: build/verify
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
	    echo "python3 $$flags"; \
	    $(call generate,$$flags,cmp); \
	    for kind in control filter float; do \
	        python3 $$flags "verify_$$kind.py"; \
	    done; \
	    python3 $$flags verify_native.py build/verify; \
	done

native-check: build/verify
	./build/verify data/native.jsonl --bench

sanitize: build/sanitize
	./build/sanitize data/native.jsonl
	python3 -I -B -W error verify_native.py build/sanitize

bench: build/verify
	./build/verify data/native.jsonl --bench

regenerate: | build
	@set -eu; $(call generate,-I -B -W error,cp)

seal:
	sha256sum $(PUBLIC) > SHA256SUMS

clean:
	rm -rf build
