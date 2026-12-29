export OMP_NUM_THREADS := 1
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1
.NOTPARALLEL:
.DELETE_ON_ERROR:
.PHONY: check python-check regenerate clean

check: python-check native-check benchmark

python-check:
	sha256sum --check SHA256SUMS
	python3 -I -B generate.py
	python3 -I -B verify.py
	python3 -I -O -B generate.py
	python3 -I -O -B verify.py
	python3 -I -B -W error generate.py
	python3 -I -B -W error verify.py
	python3 -I -B -W error test_oracle.py

regenerate:
	python3 -I -B -W error generate.py --write
	python3 -I -B -W error verify.py

clean:
	rm -rf .build

include native/rules.mk
