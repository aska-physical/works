#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" HF_HUB_OFFLINE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c SHA256SUMS
python3 -I -B verify.py --check certificate.json
for options in "-I -B" "-I -O -B" "-I -B -W error" "-I -O -B -W error"; do
    read -ra flags <<< "$options"
    python3 "${flags[@]}" verify.py | cmp - certificate.json
    python3 "${flags[@]}" panel.py | cmp - panel.json
    python3 "${flags[@]}" controls.py
    python3 "${flags[@]}" mutations.py
    echo "PASS $options"
done
