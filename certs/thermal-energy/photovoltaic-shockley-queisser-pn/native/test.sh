#!/bin/sh
# A parse failure, build failure or crash cannot count as a numerical kill.
set -eu
vectors=build/vectors.txt
invalid=build/bad-table.txt
log=build/test.log
trap 'rm -f "$invalid" "$log" build/fault.c build/fault.o build/fault' EXIT

expect_status() {
    want=$1
    shift
    status=0
    "$@" > "$log" 2>&1 || status=$?
    if [ "$status" -ne "$want" ]; then
        cat "$log" >&2
        echo "expected status $want, received $status" >&2
        exit 1
    fi
}

rejections=0
invalid_field() {
    awk -v row="$1" -v col="$2" -v value="$3" \
        'NR == row { $col = value } { print }' "$vectors" > "$invalid"
    expect_status 2 build/check-san "$invalid"
    rejections=$((rejections + 1))
}

invalid_field 1 1 0
invalid_field 16 1 4001
invalid_field 2 1 320
invalid_field 1 2 0
invalid_field 1 2 20001
col=0
for pair in -1/5001 -1/2001 0/65 0/5 -1/17 -1/101 0/10001 0/2001 0/2001 -1/65 -1/65; do
    col=$((col + 1))
    invalid_field 17 "$col" "${pair%/*}"
    invalid_field 17 "$col" "${pair#*/}"
done
invalid_field 17 1 123456789012345678901234567890
invalid_field 17 1 1.5
head -n 8206 "$vectors" > "$invalid"
expect_status 2 build/check-san "$invalid"
cat "$vectors" > "$invalid"
echo '1' >> "$invalid"
expect_status 2 build/check-san "$invalid"
echo "Rejected $((rejections + 2)) malformed or out-of-range input tables"

kills=0
mutate() {
    path=$1
    case "$path" in
        scalar) flags=$SCALAR; others='build/avx2.o build/avx512f.o' ;;
        AVX2) flags=$AVX2; others='build/scalar.o build/avx512f.o' ;;
        AVX-512F) flags=$AVX512F; others='build/scalar.o build/avx2.o' ;;
    esac
    sed "s|$2|$3|" native/kernels.c > build/fault.c
    # Use the same optimisations and warnings as the unmodified objects.
    $CC $RELEASE $flags -c build/fault.c -o build/fault.o
    $CC $RELEASE build/check.o $others build/fault.o -o build/fault
    expect_status 42 build/fault "$vectors"
    grep -q "^$path row " "$log"
    kills=$((kills + 1))
}

mutate scalar 'take_if_less(energy, gap, flux)' 'take_if_less(energy, add(gap, broadcast(1)), flux)'
mutate scalar 'mul(dark, excess)' 'add(dark, excess)'
mutate scalar 'combined = add(vt, vb)' 'combined = sub(vt, vb)'
mutate AVX2 'mul(energy, missed)' 'mul(gap, missed)'
mutate AVX2 'sub(mul(source, shunt), v)' 'add(mul(source, shunt), v)'
mutate AVX2 'minimum(jt, jb)' 'minimum(jt, jt)'
mutate AVX-512F 'sub(sub(incident, subgap), useful)' 'sub(incident, subgap)'
mutate AVX-512F 'denominator = add(shunt, rs)' 'denominator = sub(shunt, rs)'
mutate AVX-512F 'mul(combined, magnitude' 'mul(vt, magnitude'
test "$kills" -eq 9
echo "Native mutations killed: $kills/9 (100%)"
