# Erdős Minimum Overlap Upper Bound: C₁b ≤ 0.380854886794216977

Explicit piecewise-constant step-function witness on $N = 876{,}544$ equal cells of $[-1, 1]$ with denominator $D = 2^{50}$, proving:

$$C_{1b} \le \frac{211593744651739772858745213356878483}{555575763863226556252763107226550272} = 0.38085488679421697612704776638982087\ldots < 0.380854886794216977$$

## Summary
- **Grid:** $N = 876{,}544$ equal cells of $[-1, 1]$ ($16\times$ refinement of the $N = 54{,}784$ grid of `[Lee2026b]` / `[Barisser2026]`)
- **Denominator:** $D = 2^{50} = 1{,}125{,}899{,}906{,}842{,}624$
- **Exact admissibility:** $0 \le H_i \le D$ for all $i$ and $2 \sum_{i=0}^{N-1} H_i = N D$ (exact unit mass $\int_{-1}^1 f = 1$)
- **Unique maximizing grid shift:** $k = +214{,}144$ ($x = +2k/N$) with exact integer overlap $T(k) = \sum_i H_i (D - H_{i-k}) = 211593744651739772858745213356878483$
- **Continuous validity:** Because $f$ and $g = 1 - f$ are piecewise constant on equal cells of width $2/N$ (and zero outside $[-1,1]$), the overlap $M(x) = \int f(t) g(t-x)\,dt$ is continuous and affine between consecutive grid shifts $x = 2k/N$, and zero for $|x| \ge 2$. Hence $\sup_{x \in \mathbb{R}} M(x) = \max_{|k| < N} 2 T(k) / (N D^2)$.
- **Lineage & Attribution (MIT):** Multi-grid refinement (`54,784 → 219,136 → 438,272 → 876,544`) of `[Lee2026b]` (MIT), `[Barisser2026]` (MIT), `[Ivers2026b]` (MIT), `[Qua2026]` (MIT), and Corollary Labs (MIT).

## Independent Zero-Float Verification

Run the one-command verifier:

```bash
./check.sh           # SHA-256 + Python exact fraction + zero-float 2-prime 128-bit NTT+CRT (~2s)
./check.sh --direct  # also runs brute-force direct O(N^2) 128-bit OpenMP scan over all 1,753,087 shifts (~2m)
```

All three verifiers (`verify.py`, `verify_ntt_crt.c`, `verify_direct_omp.c`) share zero code, use zero floating-point arithmetic, and agree bit-for-bit on $k = +214{,}144$ and $T = 211593744651739772858745213356878483$.
