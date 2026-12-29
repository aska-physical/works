override export OMP_NUM_THREADS := 1

.NOTPARALLEL:
.PHONY: check python-check regenerate clean

check: python-check native-check

include native.mk

python-check:
	sha256sum --check SHA256SUMS
	python3 -I -B generate.py
	python3 -I -B verify.py
	python3 -I -O -B generate.py
	python3 -I -O -B verify.py
	python3 -I -B -W error generate.py
	python3 -I -B -W error verify.py
	python3 -I -B -W error mutate.py

regenerate:
	python3 -I -B -W error generate.py --write

build:
	mkdir -p build

clean:
	rm -f $(NATIVE_OBJ) $(NATIVE_INSTRUMENTED) build/check build/check-san build/mutant
