override export OMP_NUM_THREADS := 1
export LC_ALL := C
PYTHON ?= python3

.NOTPARALLEL:
.PHONY: check certificates regenerate mutations clean

check: certificates mutations native-check
	@echo 'All checks passed'

certificates:
	@set -eu; sandbox=$$(mktemp -d); trap 'rm -rf "$${sandbox:?}"' EXIT; \
	for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "Checking with $(PYTHON) $$flags"; \
		$(PYTHON) $$flags generate.py "$$sandbox/data"; \
		diff -ru data "$$sandbox/data"; \
		$(PYTHON) $$flags verify.py "$$sandbox/data"; \
		$(PYTHON) $$flags quartz.py; \
		$(PYTHON) $$flags test_domain.py; \
		rm -r "$$sandbox/data"; \
	done
	cd data && sha256sum --strict --check SHA256SUMS

regenerate:
	$(PYTHON) -I -B -W error generate.py data
	$(PYTHON) -I -B -W error verify.py

mutations:
	$(PYTHON) -I -B -W error mutate.py

clean:
	rm -rf build

include native.mk
