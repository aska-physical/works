override export OMP_NUM_THREADS := 1
override export WEIGHTS := 0
PYTHON := python3

.NOTPARALLEL:
.PHONY: check proofs mutations native regenerate clean

check: proofs mutations native

proofs:
	$(PYTHON) -I -B generate.py
	$(PYTHON) -I -B verify.py
	$(PYTHON) -I -O -B generate.py
	$(PYTHON) -I -O -B verify.py
	$(PYTHON) -I -B -W error generate.py
	$(PYTHON) -I -B -W error verify.py
	sha256sum --check --strict SHA256SUMS

mutations:
	$(PYTHON) -I -B -W error mutate.py

native:
	$(MAKE) -C native check

regenerate:
	$(PYTHON) -I -B -W error generate.py --write

clean:
	$(MAKE) -C native clean
