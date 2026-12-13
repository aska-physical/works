export OMP_NUM_THREADS := 1
PYTHON ?= python3

.PHONY: check exact regenerate mutations vectors native bench clean

check: exact mutations native

exact:
	$(PYTHON) -I -B certificates.py
	$(PYTHON) -I -O -B certificates.py
	$(PYTHON) -I -B -W error certificates.py
	sha256sum -c SHA256SUMS

regenerate:
	$(PYTHON) -I -B -W error certificates.py --write
	$(MAKE) exact

mutations:
	$(PYTHON) -I -B -W error mutations.py

vectors:
	$(PYTHON) -I -B -W error vectors.py

native: vectors
	$(MAKE) -f native/Makefile check

bench: vectors
	$(MAKE) -f native/Makefile bench

clean:
	rm -rf build
