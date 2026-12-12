override export OMP_NUM_THREADS := 1
PYTHON ?= python3
.NOTPARALLEL:
.PHONY: check exact table native bench regenerate clean

check: exact native

exact:
	@set -eu; mkdir -p build/replay/certificates; \
	for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags verify.py; \
		(cd build/replay && $(PYTHON) $$flags ../../oracle.py); \
		cmp SHA256SUMS build/replay/SHA256SUMS; \
		diff -r certificates build/replay/certificates; \
		$(PYTHON) $$flags tests.py; \
	done
	sha256sum --strict --check SHA256SUMS

table:
	@set -eu; mkdir -p build; \
	for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags batch.py"; \
		$(PYTHON) $$flags batch.py; \
		sha256sum --strict --check native/table.sha256; \
	done

native: table
	$(MAKE) -C native check

bench:
	mkdir -p build
	$(PYTHON) -I -B -W error batch.py
	sha256sum --strict --check native/table.sha256
	$(MAKE) -C native bench

regenerate:
	mkdir -p certificates
	$(PYTHON) -I -B -W error oracle.py
	$(PYTHON) -I -B -W error verify.py

clean:
	rm -rf build
