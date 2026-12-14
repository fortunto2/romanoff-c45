"""Reconstruct the R0 input table from integer factors, independently of prep.py."""

import json
import math
from fractions import Fraction
from pathlib import Path

from flint import fmpz

HERE = Path(__file__).resolve().parent
T0, T1 = 300, 1200


def read(name):
    return json.loads((HERE / name).read_text())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def order(p, t):
    """First return to 1, with no factorization of p - 1 or t."""
    x = 1
    for k in range(1, t + 1):
        x = (2 * x) % p
        if x == 1:
            return k
    raise ValueError(f"{p} does not divide 2^{t} - 1")


def check_weight(row, exact):
    # JSON numbers are binary64 inputs to the engine. Use their exact dyadic values.
    lo, hi = row["f_lo"], row["f_up"]
    require(0 < lo <= hi and math.isfinite(hi), f"invalid weight {row}")
    require(Fraction(lo) <= exact <= Fraction(hi), f"weight misses {exact} in {row}")
    require(lo == hi or math.nextafter(lo, math.inf) == hi, f"loose interval {row}")


def main():
    inp = read("E.tails.in.json")
    require(inp["primes"] == "primes.json" and inp["lmax"] == 3_000_000, "unexpected input")
    table = read(inp["primes"])
    require((table["T0"], table["T1"]) == (T0, T1), "unexpected order cutoffs")
    a = read("fac300_41e4cdd6.json")
    b = read("fac1200_fdb_af082adc.json")
    products = {}
    small, big, seen = [], [], set()
    skipped = 0
    for t in range(1, T1 + 1):
        factors = (a if t <= T0 else b)[str(t)]
        # Inductively this checks the product is Phi_t(2), even for partial factorizations.
        products[t] = math.prod(p**e for p, e in factors)
        require(
            math.prod(products[d] for d in range(1, t + 1) if t % d == 0) == (1 << t) - 1,
            f"factor product mismatch at order {t}",
        )
        weights = []
        for p, e in factors:
            require(type(p) is int and type(e) is int and p > 2 and e > 0, f"bad factor at {t}")
            if t > T0 and p >= 10**100:
                skipped += 1
                continue
            require(fmpz(p).is_prime(), f"composite factor {p} at {t}")
            k = order(p, t)
            if k != t:
                require(t % p == 0 and t % k == 0, f"unexpected order {k} for {p} at {t}")
                continue
            require(p not in seen, f"duplicate prime {p}")
            seen.add(p)
            if t <= T0:
                small.append((p, t))
            else:
                weights.append(Fraction(1, p - 2))
        if weights:
            big.append((t, len(weights), sum(weights)))

    for row, (p, t) in zip(table["small"], sorted(small), strict=True):
        require((row["p"], row["t"]) == (str(p), t), f"expected prime {p} of order {t}")
        check_weight(row, Fraction(1, p - 2))
    for row, (t, n, total) in zip(table["big"], big, strict=True):
        require((row["t"], row["n"]) == (t, n), f"expected {n} primes of order {t}")
        check_weight(row, total)
    print(
        f"PASS: {len(small)} small primes, {len(seen) - len(small)} big primes in {len(big)} orders"
    )
    print(f"Checked all {T1} products. Skipped {skipped} factors >= 10^100 in the big range.")


if __name__ == "__main__":
    main()
