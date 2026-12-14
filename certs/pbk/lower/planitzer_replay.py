"""Replay of the lower bounds in S. Planitzer, "On integers of the form p+g^n", master's thesis, TU Graz 2015,
doi:10.3217/kydpy-6rg98, Theorem 5.1.1 / Table 5.1, for g = 3, 5, 6, 7, 10, from the thesis's own data.

The appendix uses g^m - 1, the printed singular-series sums, 8 and C0 = 0.6601.
Compute both the full pair term and the singleton shortcut, then the full term
with the note's upper bound on C0. Truncating the shortcut to six places gives
Table 5.1. This float comparison is separate from the certified lower bounds.
The one-off Python cross-check enumerates at most 999999 classes per modulus
so it can compare the two normalizations independently of the Rust enumerator.
"""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

# g: (m, l primes, printed S_g(t, m) upper bounds by t | m, printed Table 5.1 value)
THESIS = {
    3: (
        12,
        (5, 7, 13, 73),
        {1: 1.033424, 2: 1.04092, 3: 1.03724, 4: 1.084614, 6: 1.093982, 12: 1.146896},
        0.073588,
    ),
    5: (6, (3, 7, 31), {1: 1.031479, 2: 1.110373, 3: 1.05887, 6: 1.164413}, 0.081702),
    6: (6, (5, 7, 31, 43), {1: 1.011509, 2: 1.074685, 3: 1.035585, 6: 1.171887}, 0.057118),
    7: (6, (3, 19, 43), {1: 1.011614, 2: 1.236272, 3: 1.032309, 6: 1.353856}, 0.060297),
    10: (6, (3, 7, 11, 13, 37), {1: 1.013981, 2: 1.047171, 3: 1.028638, 6: 1.093934}, 0.056825),
}
C0 = 0.6601


def odd_prime_factors(n: int) -> list[int]:
    out, p = [], 3
    n //= n & -n
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 2
    return out + ([n] if n > 1 else [])


C0_UP = 0.66016181584686958


def evaluate(g, modulus):
    m, ell, sup, _ = THESIS[g]
    pw = [pow(g, a, modulus) for a in range(m)]
    if pow(g, m, modulus) != 1 or len(set(pw)) != m:
        raise ValueError(f"g={g} incorrect period modulo {modulus}")
    patterns = Counter(
        tuple(a for a, x in enumerate(pw) if math.gcd(x - k, modulus) == 1) for k in range(modulus)
    )
    # For even modulus only one parity survives. Both moments per surviving
    # class double. Higher prime powers leave the local ratios unchanged.
    parity = 2 if modulus % 2 == 0 else 1
    fg = math.prod((p - 1) / (p - 2) for p in odd_prime_factors(g))
    plin = parity * math.prod(q / (q - 1) for q in ell)
    pquad = parity * math.prod(q / (q - 2) for q in ell)
    c1 = plin / (m * math.log(g))
    c2 = 8 * fg * pquad / (m * m * math.log(g) ** 2)

    def value(u, constant, shortcut):
        if shortcut and len(u) == 1:
            return c1
        q = sum(sup[math.gcd(x - y, m)] for x in u for y in u)
        return max(
            0.0,
            max(
                2 / (j + 1) * c1 * len(u) - constant * c2 * q / (j * (j + 1)) for j in range(1, 60)
            ),
        )

    def average(constant, shortcut=False):
        return (
            math.fsum(c * value(u, constant, shortcut) for u, c in patterns.items() if u) / modulus
        )

    single = sum(c for u, c in patterns.items() if len(u) == 1)
    weights = {u: c * parity for u, c in patterns.items() if u}
    return (average(C0), average(C0, True), average(C0_UP)), single, weights


def replay(g):
    m, ell, _, printed = THESIS[g]
    reduced, original = math.prod(ell), g**m - 1
    if list(ell) != odd_prime_factors(original):
        raise ValueError(f"g={g} invalid odd squarefree part")
    values, single, weights = evaluate(g, reduced)
    lifted, single_orig, weights_orig = evaluate(g, original)
    # Exact equality of normalized multiplicities for every contributing pattern.
    if weights.keys() != weights_orig.keys() or any(
        weights[u] * original != weights_orig[u] * reduced for u in weights
    ):
        raise ValueError(f"g={g} normalized pattern counts differ")
    if not all(math.isclose(a, b, rel_tol=1e-14) for a, b in zip(values, lifted)):
        raise ValueError(f"g={g} normalized values differ")
    full, shortcut, valid = values
    if math.floor(shortcut * 10**6) != round(printed * 10**6):
        raise ValueError(f"g={g} truncated shortcut differs from Table 5.1")
    return {
        "reduced": reduced,
        "original": original,
        "single": single,
        "single_original": single_orig,
        "full": f"{full:.10f}",
        "shortcut": f"{shortcut:.10f}",
        "full_upper_c0": f"{valid:.10f}",
        "printed": f"{printed:.6f}",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--expected", type=Path)
    args = parser.parse_args()
    print(f"Full pair term and shortcut at C0={C0}, then full pair term at C0=0.66016181584686958")
    print("  g reduced original single(red/orig)       full     shortcut    full_upper   printed")
    rows = {}
    for g in THESIS:
        row = rows[str(g)] = replay(g)
        print(
            f"{g:3} {row['reduced']:7} {row['original']:8} {row['single']:6}/{row['single_original']:<7}"
            f" {row['full']} {row['shortcut']} {row['full_upper_c0']} {row['printed']}"
        )
    if args.expected and rows != json.loads(args.expected.read_text())["planitzer"]:
        raise SystemExit("Planitzer replay differs from expected results")
