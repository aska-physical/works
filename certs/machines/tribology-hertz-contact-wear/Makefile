override export OMP_NUM_THREADS := 1
PYTHON ?= python3

.NOTPARALLEL:
.PHONY: check exact native regenerate clean

check: exact native

exact:
	@set -eu; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags generate.py --check; \
		$(PYTHON) $$flags verify.py; \
		$(PYTHON) $$flags tests.py; \
		$(PYTHON) $$flags mutate.py; \
	done
	sha256sum --strict --check SHA256SUMS

native:
	$(MAKE) -C native check

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	$(PYTHON) -I -B -W error verify.py

clean:
	$(MAKE) -C native clean
