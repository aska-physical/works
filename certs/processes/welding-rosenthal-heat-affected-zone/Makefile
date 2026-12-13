.DEFAULT_GOAL := check
override export OMP_NUM_THREADS := 1
PYTHON ?= python3
SCRIPTS := generate.py verify.py tests.py check_schedules.py mutate.py integrity.py

.PHONY: check exact native regenerate clean
.NOTPARALLEL:

check: exact native
	@echo "All checks passed (OMP_NUM_THREADS=$(OMP_NUM_THREADS))"

exact:
	@set -eu; for mode in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$mode"; \
		for script in $(SCRIPTS); do $(PYTHON) $$mode "$$script"; done; \
	done
	sha256sum --strict --check SHA256SUMS

native:
	$(MAKE) -C native check

regenerate:
	$(PYTHON) -I -B -W error generate.py --write
	$(PYTHON) -I -B -W error verify.py
	$(PYTHON) -I -B -W error integrity.py --write

clean:
	$(MAKE) -C native clean
