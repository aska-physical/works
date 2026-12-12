export OMP_NUM_THREADS := 1
PYTHON ?= python3

.PHONY: check python data native crosscheck bench clean

check: python native
	$(PYTHON) -I -B -W error crosscheck.py
	sha256sum -c SHA256SUMS

python:
	$(PYTHON) -I -B certificates.py
	$(PYTHON) -I -O -B certificates.py
	$(PYTHON) -I -B -W error certificates.py
	$(PYTHON) -I -B -W error mutate.py

data:
	$(PYTHON) -I -B -W error certificates.py --write

native:
	$(MAKE) -C native check

crosscheck:
	$(MAKE) -C native build/check
	$(PYTHON) -I -B -W error crosscheck.py

bench:
	$(MAKE) -C native build/check
	./native/build/check --bench

clean:
	$(MAKE) -C native clean
