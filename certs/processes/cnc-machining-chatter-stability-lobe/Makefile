# SPDX-License-Identifier: Apache-2.0
export OMP_NUM_THREADS := 1
WEIGHTS := 0
.NOTPARALLEL:
.PHONY: check python regen clean FORCE

check: python native-check native-mutations benchmark

# A check always regenerates the large transient files. Tracked records
# are read-only unless the maintainer explicitly requests regeneration.
build/grid.txt: FORCE | build
	python3 -I -B generate.py --grid

python: build/grid.txt
	python3 -I -B verify.py --grid
	python3 -I -O -B generate.py
	python3 -I -O -B verify.py --grid
	python3 -I -B -W error generate.py
	python3 -I -B -W error verify.py --grid
	sha256sum -c SHA256SUMS
	python3 -I -B -W error test_law.py
	python3 -I -B -W error test_index.py
	python3 -I -B -W error mutate.py

regen:
	python3 -I -B -W error generate.py --write --grid

build:
	mkdir -p $@

clean:
	rm -rf build

include native/build.mk
