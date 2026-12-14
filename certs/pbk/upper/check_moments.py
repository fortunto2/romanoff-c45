"""Moment check of a base histogram, independent of the dynamic program that built it.

For the base primes q (period T0 = lcm(12, ord_q b)) and a uniform a mod M0, nu(a) = #{r mod T0 : gcd(a - b^r, M0) = 1}.
Exactly: sum_a 1 = M0, sum_a nu = T0 phi(M0), and sum_a nu^2 = T0 sum_{c mod T0} prod_q (q - 2 + [ord_q b | c])
(a pair r, r + c survives at q in q - 1 classes if ord_q b | c, else q - 2). The check compares these with
seed_histogram.txt.gz of each certificate (lines "nu count"). Python loop over T0 * |base| <= 1.8e7 steps, about ten
seconds per base; a one-off check, not a kernel.

usage: python3 check_moments.py certs/b3 certs/b5 ...
"""

import gzip
import math
import sys
from pathlib import Path

from sympy import isprime, n_order


def check(cert: Path, b: int) -> bool:
    base = [int(x) for x in (cert / "base.txt").read_text().strip().split(",")]
    if len(set(base)) != len(base) or not all(isprime(q) and b * (b - 1) % q for q in base):
        raise ValueError(f"b={b} invalid base primes")
    o = {q: n_order(b, q) for q in base}
    t0 = math.lcm(12, *o.values())
    m0 = m1 = m2 = 0
    with gzip.open(cert / "seed_histogram.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            nu, c = map(int, line.split())
            if c < 0 or not 0 <= nu <= t0:
                raise ValueError(f"b={b} invalid histogram entry")
            m0, m1, m2 = m0 + c, m1 + c * nu, m2 + c * nu * nu
    e2 = t0 * sum(math.prod(q - 1 if c % o[q] == 0 else q - 2 for q in base) for c in range(t0))
    ok = (m0, m1, m2) == (math.prod(base), t0 * math.prod(q - 1 for q in base), e2)
    print(f"b={b}: {len(base)} base primes, T0={t0}: count, sum nu, sum nu^2 {'exact' if ok else 'MISMATCH'}")
    return ok


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    res = [check(Path(d), int(Path(d).name.lstrip("b"))) for d in sys.argv[1:]]
    sys.exit(0 if all(res) else 1)
