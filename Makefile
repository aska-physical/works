override export OMP_NUM_THREADS := 1
PYTHON ?= python3

.NOTPARALLEL:
.PHONY: check python generate native clean

check: python native

python:
	sha256sum --check --strict SHA256SUMS
	@set -e; for flags in '-I -B' '-I -O -B' '-I -B -W error'; do \
		echo "$(PYTHON) $$flags"; \
		$(PYTHON) $$flags generate.py --check; \
		$(PYTHON) $$flags verify.py; \
		$(PYTHON) $$flags tests/regression.py; \
		$(PYTHON) $$flags mutate.py; \
	done

generate:
	$(PYTHON) -I -B -W error generate.py --write

native:
	$(MAKE) -C native check
	$(PYTHON) -I -B -W error tests/native_bridge.py

clean:
	$(MAKE) -C native clean
