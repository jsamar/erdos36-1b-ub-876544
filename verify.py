#!/usr/bin/env python3
"""Zero-float standard-library verifier for the N=876,544 Erdős #36 upper bound witness."""
import hashlib, json, sys
from fractions import Fraction
from decimal import Decimal, getcontext

getcontext().prec = 60

EXPECTED_T = 211593744651739772858745213356878483
EXPECTED_K = 214144
EXPECTED_CEIL18 = "0.380854886794216977"

def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "construction.json"
    raw = open(path, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    d = json.loads(raw)
    N, D, H = d["N"], d["D"], d["H"]

    assert N == 876544 and D == (1 << 50) and len(H) == N
    assert all(isinstance(x, int) and 0 <= x <= D for x in H), "Bounds failed"
    assert 2 * sum(H) == N * D, "Exact unit mass failed"

    # Exact direct integer sum at maximizing shift k = +214144
    T = sum(H[i] * (D - H[i - EXPECTED_K]) for i in range(EXPECTED_K, N))
    assert T == EXPECTED_T, f"T mismatch: {T} != {EXPECTED_T}"

    frac = Fraction(2 * T, N * D * D)
    dec = Decimal(frac.numerator) / Decimal(frac.denominator)
    scale18 = 10 ** 18
    num18 = (frac.numerator * scale18 + frac.denominator - 1) // frac.denominator
    ceil18 = f"0.{num18:018d}"
    assert ceil18 == EXPECTED_CEIL18, f"Ceiling mismatch: {ceil18}"

    print(f"[verify.py] SHA-256  = {sha}")
    print(f"[verify.py] Exact T  = {T} at k=+{EXPECTED_K}")
    print(f"[verify.py] Fraction = {frac.numerator} / {frac.denominator}")
    print(f"[verify.py] Decimal  = {str(dec)[:37]}...")
    print(f"[verify.py] DONE: C_1b <= {ceil18} verified.")

if __name__ == "__main__":
    main()
