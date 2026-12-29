#!/bin/sh
# Compile one altered kernel at a time. Pass the compiler and flags as arguments.
set -eu
if [ "$#" -eq 0 ]; then
    echo 'usage: sh tests/native_faults.sh CC [flags...]' >&2
    exit 2
fi
baseline=$(build/verify --check)
engines=${baseline#native engines=}
engines=${engines%% *}
case "$engines" in
    scalar|scalar,avx2|scalar,avx512f|scalar,avx2,avx512f) ;;
    *) echo "unexpected engine list in $baseline" >&2; exit 1 ;;
esac

work=$(mktemp -d)
trap 'rm -r -- "${work:?}"' 0
trap 'exit 1' HUP INT TERM
killed=0
fault() {
    case ",$engines," in
        *,"$1",*) ;;
        *) return 0 ;;
    esac
    expected="$1 $2 mismatch at row $3"
    # Literal matching avoids treating C punctuation as a regular expression.
    awk -v old="$4" -v new="$5" '
        {
            at = index($0, old)
            if (at) {
                tail = substr($0, at + length(old))
                if (index(tail, old)) exit 1
                $0 = substr($0, 1, at-1) new tail
                edits++
            }
            print
        }
        END { if (edits != 1) exit 1 }
    ' native/engine.c > "$work/engine.c"
    shift 5
    "$@" -Inative "$work/engine.c" native/verify.c -o "$work/verify"
    status=0
    "$work/verify" --check > "$work/out" 2> "$work/err" || status=$?
    if [ "$status" -ne 1 ] || [ -s "$work/out" ] || [ "$(cat "$work/err")" != "$expected" ]; then
        echo "expected '$expected', got exit $status" >&2
        cat "$work/out" "$work/err" >&2
        exit 1
    fi
    killed=$((killed+1))
}

fault scalar L 0 '2*in->x[K2_N][j]' '3*in->x[K2_N][j]' "$@"
fault scalar J 0 '2*a*b*dot' 'a*b*dot' "$@"
fault avx2 L 1 '_mm256_add_epi64(LOAD(LEFT), LOAD(RIGHT))' \
    '_mm256_add_epi64(LOAD(LEFT), LOAD(LEFT))' "$@"
fault avx2 J 1 '_mm256_mul_epi32(a, sin1)' '_mm256_mul_epi32(a, sin2)' "$@"
fault avx512f L 1 '_mm512_add_epi64(LOAD(LEFT), LOAD(RIGHT))' \
    '_mm512_add_epi64(LOAD(LEFT), LOAD(LEFT))' "$@"
fault avx512f J 1 '_mm512_mul_epi32(a, sin1)' '_mm512_mul_epi32(a, sin2)' "$@"
echo "native source mutations killed=$killed engines=$engines"
