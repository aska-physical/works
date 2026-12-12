export OMP_NUM_THREADS := 1
export ASAN_OPTIONS := detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS := halt_on_error=1:print_stacktrace=1

PY = python3 -I -B
STRICT = -std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize
OPT = $(STRICT) -O3
SAN = $(STRICT) -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie -no-pie
NATIVE = native/main.c native/kernels.c
REPLAY = import runpy; runpy.run_path("oracle.py")["replay"]

.PHONY: check oracle regenerate test benchmark mutations clean
check: test mutations
	build/verify build/batch.bin bench

build certificates:
	mkdir -p $@

build/verify: $(NATIVE) native/kernels.h Makefile | build
	$(CC) $(OPT) $(NATIVE) -o $@

build/sanitised: $(NATIVE) native/kernels.h Makefile | build
	$(CC) $(SAN) $(NATIVE) -o $@

oracle: | build
	$(PY) oracle.py
	$(PY) -O oracle.py
	$(PY) -W error -c '$(REPLAY)(table=True)'

regenerate: | build certificates
	$(PY) -c '$(REPLAY)(install=True, table=True)'

test: oracle build/verify build/sanitised
	build/verify build/batch.bin
	build/sanitised build/batch.bin
	$(PY) -W error tests/reject.py

mutations: oracle build/verify build/sanitised
	$(PY) -W error tests/mutate.py '$(CC)' '$(OPT)' '$(SAN)'

benchmark: oracle build/verify
	build/verify build/batch.bin bench

clean:
	for file in build/verify build/sanitised build/batch.bin; do \
		if test -f "$$file"; then rm "$$file"; fi; \
	done
