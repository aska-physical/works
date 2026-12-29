.DEFAULT_GOAL := check
export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON ?= python3
WEIGHTS=0
CERT := certs/structure.json
REPORT := certs/results.txt
STRICT := $(PYTHON) -I -B -W error

# Include the source, test code, documents and certificates. No git dependency.
manifest = find . \( -path './.git' -o -path './build' \) -prune -o \
    -type f ! -path './SHA256SUMS' -printf '%P\0' | sort -z | xargs -0 sha256sum

.PHONY: check hashes proof regenerate clean FORCE
.NOTPARALLEL: check
check: hashes proof native-check
	OMP_NUM_THREADS=1 build/engine benchmark < build/cases.txt

hashes: | build
	@$(manifest) > build/SHA256SUMS
	cmp SHA256SUMS build/SHA256SUMS
	sha256sum --strict -c SHA256SUMS

proof: | build
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
	    echo "$(PYTHON) $$flags"; \
	    $(PYTHON) $$flags scripts/generate.py > build/structure.json; \
	    cmp $(CERT) build/structure.json; \
	    $(PYTHON) $$flags scripts/verify.py build/structure.json > build/results.txt; \
	    cmp $(REPORT) build/results.txt; \
	done
	cat build/results.txt
	$(STRICT) scripts/test.py

# Always recreate the oracle, even if the previous build left a table behind.
build/cases.txt: FORCE | build
	$(STRICT) scripts/cases.py > $@.tmp
	mv $@.tmp $@

regenerate: | build
	$(STRICT) scripts/generate.py > build/structure.json
	$(STRICT) scripts/verify.py build/structure.json > build/results.txt
	cp build/structure.json $(CERT)
	cp build/results.txt $(REPORT)
	@$(manifest) > build/SHA256SUMS
	cp build/SHA256SUMS SHA256SUMS

build:
	mkdir -p build

clean:
	rm -rf build

include native/build.mk
