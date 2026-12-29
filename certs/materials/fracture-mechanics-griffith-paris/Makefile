export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON ?= python3
CERT := certs/fracture.json

# Work from the source tree even when no version control metadata is present.
manifest = find . -path ./.git -prune -o -path ./build -prune -o \
           -type f ! -path ./SHA256SUMS -printf '%P\0' | sort -z | xargs -0 sha256sum

.PHONY: check proof hashes native bench regenerate clean

check: hashes proof native
	$(MAKE) -C native bench

proof: | build
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags generate.py > build/fracture.json; \
		cmp $(CERT) build/fracture.json; \
		$(PYTHON) $$flags verify.py build/fracture.json; \
		$(PYTHON) $$flags tests/identities.py; \
	done
	$(PYTHON) -I -B -W error tests/python.py

hashes: | build
	@$(manifest) > build/SHA256SUMS
	cmp SHA256SUMS build/SHA256SUMS
	sha256sum -c --strict SHA256SUMS

native:
	$(MAKE) -C native all sanitize
	$(PYTHON) -I -B -W error tests/native.py

bench:
	$(MAKE) -C native bench

# Only this explicit target replaces the published witnesses and checksums.
regenerate: | build
	$(PYTHON) -I -B -W error generate.py > build/fracture.json
	$(PYTHON) -I -B -W error verify.py build/fracture.json
	cp build/fracture.json $(CERT)
	@$(manifest) > build/SHA256SUMS
	cp build/SHA256SUMS SHA256SUMS

build:
	mkdir -p $@

clean:
	rm -rf build
