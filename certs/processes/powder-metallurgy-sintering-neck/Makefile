override export OMP_NUM_THREADS := 1
override export WEIGHTS := 0
PYTHON := python3
STRICT := $(PYTHON) -I -B -W error

.NOTPARALLEL:
.PHONY: check portable proofs tests mutations native regenerate clean

check: portable native

portable: proofs tests mutations

proofs:
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B generate.py
	$(PYTHON) -I -O -B verify.py
	$(STRICT) generate.py
	$(STRICT) verify.py --export-schedules
	sha256sum --strict --check SHA256SUMS

tests:
	$(STRICT) tests.py

mutations:
	$(STRICT) mutations.py

native: proofs
	$(MAKE) -C native check

regenerate:
	$(STRICT) generate.py --write
	$(STRICT) verify.py
	sha256sum --strict --check SHA256SUMS

clean:
	$(MAKE) -C native clean
	rm -f build/schedules.txt
	@rmdir --ignore-fail-on-non-empty build 2>/dev/null || true
