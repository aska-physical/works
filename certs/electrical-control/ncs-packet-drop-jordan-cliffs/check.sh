#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ulimit -v 148480
sha256sum -c SHA256SUMS
for options in "-I -B" "-I -O -B" "-I -B -W error"; do
    read -r -a flags <<< "$options"
    for name in exact swing orbit; do
        python3 "${flags[@]}" "$name.py" | cmp - "$name.json"
        echo "PASS $name $options"
    done
done
