override export OMP_NUM_THREADS := 1
PYTHON ?= python3

.NOTPARALLEL:
.PHONY: check exact native regenerate clean

check: exact native
	$(MAKE) -C native clean

exact:
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		$(PYTHON) $$mode generate.py --check; \
		$(PYTHON) $$mode verify.py; \
		$(PYTHON) $$mode tests.py; \
		$(PYTHON) $$mode mutate.py; \
	done
	sha256sum --strict --check SHA256SUMS

native:
	$(MAKE) -C native check

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	$(PYTHON) -I -B -W error verify.py

clean:
	$(MAKE) -C native clean
