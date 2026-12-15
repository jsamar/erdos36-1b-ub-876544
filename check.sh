#!/usr/bin/env bash
set -euo pipefail
echo "=== 1. SHA-256 Check ==="
sha256sum -c SHA256SUMS
echo "=== 2. Pure Python Exact Fraction & Mass Check ==="
python3 verify.py construction.json
echo "=== 3. Zero-Float 2-Prime 128-bit NTT+CRT Check (all 1,753,087 shifts) ==="
gcc -O3 verify_ntt_crt.c -o verify_ntt_crt
./verify_ntt_crt construction.json
echo "=== 4. Optional Direct O(N^2) 128-bit OpenMP Check (pass --direct) ==="
if [[ "${1:-}" == "--direct" ]]; then
    gcc -O3 -march=native -fopenmp verify_direct_omp.c -o verify_direct_omp
    ./verify_direct_omp construction.json
fi
echo "ALL CHECKS PASSED: C_1b <= 0.380854886794216977"
