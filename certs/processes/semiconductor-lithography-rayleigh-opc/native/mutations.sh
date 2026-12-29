#!/bin/sh
# Compile each single edit in exactly one engine. A build error, crash,
# or a mismatch in an unrelated field does not count as a killed mutant.
set -efu
count=0
while IFS='|' read -r path field before after; do
    awk -v old="$before" -v new="$after" '
        {
            at = index($0, old)
            if (at) {
                rest = substr($0, at + length(old))
                if (index(rest, old)) exit 1
                $0 = substr($0, 1, at - 1) new rest
                edits++
            }
            print
        }
        END { if (edits != 1) exit 1 }
    ' kernel.c >build/mutant.c
    case "$path" in
        scalar)  flags=$SCALAR;  others="build/avx2.o build/avx512f.o" ;;
        avx2)    flags=$AVX2;    others="build/scalar.o build/avx512f.o" ;;
        avx512f) flags=$AVX512F; others="build/scalar.o build/avx2.o" ;;
        *) exit 1 ;;
    esac
    $CC $BASE $flags -I. -c build/mutant.c -o build/mutant.o
    $CC $BASE build/check.o build/reference.o $others build/mutant.o -o build/mutant
    status=0
    ./build/mutant >build/mismatch 2>&1 || status=$?
    if [ "$status" -ne 1 ] || ! grep -q "^mismatch $path $field column " build/mismatch; then
        echo "Unexpected result for $path edit to $field" >&2
        cat build/mismatch >&2
        exit 1
    fi
    count=$((count + 1))
done <<'EDITS'
scalar|image|mul(splat(2), middle)|mul(splat(3), middle)
scalar|overlap|q < 5|q < 4
scalar|window|splat(4), LOAD(MAX_CD)|splat(3), LOAD(MAX_CD)
avx2|print|ge(exposure, limit)|ge(exposure, add(limit, splat(1)))
avx2|energy|STORE(ENERGY, energy)|STORE(ENERGY, correlation(pupil, 1))
avx2|legal|xor_bits(colours, zero)|xor_bits(colours, xor_bits(zero, splat(-1)))
avx512f|window|splat(10000), wave|splat(9999), wave
avx512f|overlap|eq(lag, splat(q))|eq(lag, splat(q + 1))
avx512f|legal|splat(1 << v)|splat(1 << ((v + 1) % 8))
EDITS
test "$count" -eq 9
echo "Native source mutations killed $count/$count (100%)"
