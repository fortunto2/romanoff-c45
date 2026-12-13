"""Brute-force check of LaVerdi's averaging rules (fractional units, coupled primes, mixed-order
translation-orbit groups) against the exact Lemma 1 sum, on small configurations.

Exact: sum_{a mod M} min(1/(2M), nu(a)/(T phi(M) lam)), nu(a) = #{r mod T: gcd(a - 2^r, M) = 1}.
Model: (1/M0) sum_{a0 mod M0} sum_atoms p * min(1/2, kappa * nu0(a0) * h), kappa = M/(T0 phi(M) lam),
with the unit tables from units.py (own code). Also checks group_table against enumeration of all
exponent tuples without the translation shortcut.
Usage: python3 -I brute.py
"""
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import product as iprod
from math import lcm, prod
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from units import cluster_table, group_table


def o2(q):
    t, x = 1, 2 % q
    while x != 1:
        x, t = 2 * x % q, t + 1
    return t


def group_full(qs):
    ds = [o2(q) for q in qs]
    D = lcm(*ds)
    r = np.arange(D)
    out = Counter()
    for choice in iprod(*[[None] + list(range(d)) for d in ds]):
        w = 1
        K = np.zeros(D, bool)
        for q, d, a in zip(qs, ds, choice):
            if a is None:
                w *= q - d
            else:
                K |= (r % d) == a
        out[F(D - int(K.sum()), D)] += w
    return out


def nu_counts(P, T):
    M = prod(P)
    a = np.arange(M, dtype=np.int64)
    nu = np.zeros(M, np.int64)
    for r in range(T):
        ok = np.ones(M, bool)
        for q in P:
            ok &= (a - pow(2, r, q)) % q != 0
        nu += ok
    return Counter(nu.tolist())


def run(base, clusters, frac, groups, lams):
    units, P = [], list(base)
    for l, pure, coup in clusters:
        units.append(cluster_table(l, pure, coup)); P += pure + [q for q, _ in coup]
    for q in frac:
        d = o2(q); units.append(Counter({F(1): q - d, F(d - 1, d): d})); P.append(q)
    for g in groups:
        units.append(group_table(g, [o2(q) for q in g])); P += g
    assert len(set(P)) == len(P)
    T = lcm(*(o2(q) for q in P)); T0 = lcm(*(o2(q) for q in base))
    M, M0 = prod(P), prod(base)
    exact = nu_counts(P, T); base_nu = nu_counts(base, T0)
    law = Counter({F(1): F(1)})
    for u in units:
        Q = sum(u.values()); nx = Counter()
        for h, w in law.items():
            for v, c in u.items():
                nx[h * v] += w * F(c, Q)
        law = nx
    phi = prod(q - 1 for q in P)
    bad = 0
    for lam in lams:
        lhs = sum(c * min(F(1, 2 * M), F(n) / (T * phi * lam)) for n, c in exact.items())
        kappa = F(M, T0 * phi) / lam
        rhs = sum(c * w * min(F(1, 2), kappa * n * h) for n, c in base_nu.items() for h, w in law.items()) / M0
        ok = lhs <= rhs
        bad += not ok
        print(f'  lam={lam}: exact {float(lhs):.12f} model {float(rhs):.12f} {"ok" if ok else "VIOLATION"}'
              f'{" (equal)" if lhs == rhs else ""}')
    # means must agree exactly (Jensen mean identity at the level of the whole configuration)
    m_ex = sum(c * n for n, c in exact.items()) / F(M * T)
    m_mo = sum(c * n for n, c in base_nu.items()) / F(M0 * T0) * sum(h * w for h, w in law.items())
    assert m_ex == m_mo, (m_ex, m_mo)
    return bad


def main():
    for g in ([11, 13], [5, 13, 17], [7, 73], [13, 17, 41], [11, 31, 41], [5, 11]):
        ds = [o2(q) for q in g]
        assert group_table(g, ds) == group_full(g), g
    print('group_table == full tuple enumeration on 6 groups')
    # lam is only a scale for the threshold; Jensen must hold at every scale, so go well past log 2
    lams = [F(693, 1000), F(3, 2), F(3), F(6), F(12), F(30)]
    cfgs = [
        ('frac 7 (ord 3) + mixed group 11,13 (10,12), T0=4', [3, 5], [], [7], [[11, 13]]),
        ('cluster 5 {31} + coupled 11 (d=2) + frac 13 (ord 12), T0=6', [3, 7], [(5, [31], [(11, 2)])], [13], []),
        ('mixed group 5,13,17 (4,12,8), T0=3', [7], [], [], [[5, 13, 17]]),
        ('cluster 3 {7} + coupled 151 (d=5) + group 5,11 (4,10), T0=2', [3], [(3, [7], [(151, 5)])], [], [[5, 11]]),
        ('frac 5 (4), 17 (8) sharing 2-power with T0=12, group 7,73 (3,9)', [3, 13], [], [5, 17], [[7, 73]]),
    ]
    bad = 0
    for name, base, cl, fr, gr in cfgs:
        print(name)
        bad += run(base, cl, fr, gr, lams)
    print('violations', bad)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
