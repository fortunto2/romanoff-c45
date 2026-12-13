"""Independent re-derivation of every unit law in A. LaVerdi's cert_r8.json (C45 < 0.48935468).

Written without reusing verify_win.py or audit_verify.py. Own sieve (numpy, smallest prime factor),
own ord_q(2) (from the factorisation of q-1 via the spf table), own unit tables:
  * fractional unit (q, d):     value 1 on q-d residues, 1-1/d on d residues
  * cluster l (pure primes of order l, coupled primes (q, d) of order d*l, gcd(d, l) = 1):
        value = (1/l) * sum_j w_j, w_j = 0 if a pure prime hits class j, else prod (1-1/d) over coupled hits
  * mixed-order group: value = 1 - |K|/D, K = union of the hit cosets a_i + d_i Z in Z/D, computed by
        direct union of cosets (numpy bit arrays), one hit exponent fixed to 0 by translation invariance.
Each table is checked: total count = prod q, mean = prod (q-1)/q (the Jensen mean identity).
Output (stdout file): one header line "nunits nprimes", then per unit "natoms" and lines "h w" with
h = ceil(value * 2^62), w = floor(count / prod q * 2^62). Also writes the added-prime list.

Usage: python3 -I units.py CERT.json OUT_UNITS OUT_PRIMES
"""
import json
import sys
from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm, prod
from pathlib import Path

import numpy as np

E = 62
ONE = 1 << E
BASE = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 61, 73, 89, 97, 109,
        113, 127, 137, 151, 157, 241, 257, 331, 397, 673, 683, 953, 1613, 2113, 2731, 8191]


def spf_table(n):
    spf = np.zeros(n + 1, dtype=np.int64)
    for p in range(2, int(n ** 0.5) + 1):
        if spf[p] == 0:
            blk = spf[p * p::p]
            blk[blk == 0] = p
    idx = np.flatnonzero(spf == 0)
    spf[idx] = idx
    return spf


def order2(q, spf):
    n = q - 1
    primes = set()
    m = n
    while m > 1:
        p = int(spf[m]); primes.add(p)
        while m % p == 0:
            m //= p
    for p in primes:
        while n % p == 0 and pow(2, n // p, q) == 1:
            n //= p
    assert pow(2, n, q) == 1
    return n


def cluster_table(l, pure, coup):
    # state: (killed, tuple sorted partial weights) -> count
    st = Counter({(0, ()): 1})
    for q in pure:
        nx = Counter()
        for (k, par), c in st.items():
            free = l - k - len(par)
            nx[(k, par)] += c * (q - l + k)          # miss, or hit an already killed class
            if free:
                nx[(k + 1, par)] += c * free
            for i in range(len(par)):
                nx[(k + 1, par[:i] + par[i + 1:])] += c
        st = nx
    for q, d in coup:
        f = F(d - 1, d)
        nx = Counter()
        for (k, par), c in st.items():
            free = l - k - len(par)
            nx[(k, par)] += c * (q - d * l + d * k)  # not a power of 2, or its class mod l is killed
            if free:
                nx[(k, tuple(sorted(par + (f,))))] += c * d * free
            for i in range(len(par)):
                nx[(k, tuple(sorted(par[:i] + (par[i] * f,) + par[i + 1:])))] += c * d
        st = nx
    out = Counter()
    for (k, par), c in st.items():
        out[(l - k - len(par) + sum(par, F(0))) / l] += c
    return out


def group_table(qs, ds):
    D = lcm(*ds)
    k = len(qs)
    out = Counter()
    for mask in range(1, 1 << k):
        H = [i for i in range(k) if mask >> i & 1]
        miss = prod(qs[i] - ds[i] for i in range(k) if not mask >> i & 1)
        h0 = H[0]
        cos0 = np.zeros(D, bool); cos0[0::ds[h0]] = True
        rest = H[1:]
        # enumerate exponents of the other hit primes
        grids = np.meshgrid(*[np.arange(ds[i]) for i in rest], indexing='ij') if rest else []
        tuples = np.stack([g.ravel() for g in grids], 1) if rest else np.zeros((1, 0), np.int64)
        r = np.arange(D)
        for t in tuples:
            K = cos0.copy()
            for i, a in zip(rest, t):
                K |= (r % ds[i]) == a
            out[F(D - int(K.sum()), D)] += miss * ds[h0]
    out[F(1)] += prod(q - d for q, d in zip(qs, ds))
    return out


def check(tab, qs):
    Q = prod(qs)
    assert sum(tab.values()) == Q, 'mass'
    assert sum(v * c for v, c in tab.items()) == prod(q - 1 for q in qs), 'Jensen mean'
    return Q


def emit(f, tab, Q):
    items = [(v, c) for v, c in sorted(tab.items()) if v > 0]   # value 0: summand exactly 0
    f.write(f'{len(items)}\n')
    for v, c in items:
        h = -((-v.numerator * ONE) // v.denominator)
        w = (c * ONE) // Q
        f.write(f'{h} {w}\n')


def main():
    cert = json.loads(Path(sys.argv[1]).read_text())
    allq = ([q for v in cert['clusters'].values() for q in v]
            + [q for v in cert['coupled'].values() for q, _ in v]
            + [q for q, _ in cert['frac_units']] + [q for g in cert['frac_mgroups'] for q in g])
    assert cert['superclusters'] == [] and 'frac_groups' not in cert
    assert sorted(cert['base']) == sorted(BASE)
    N = max(allq) + 1
    spf = spf_table(N)
    isp = lambda n: n > 2 and spf[n] == n
    T0 = lcm(*(order2(q, spf) for q in BASE))
    assert T0 == cert['T0'] == 12252240
    assert all(isp(q) for q in allq), 'non-prime'
    assert len(set(allq)) == len(allq) and not set(allq) & set(BASE), 'duplicate'
    moduli = sorted(set(map(int, cert['clusters'])) | set(map(int, cert['coupled'])))
    for l in moduli:
        assert isp(l) and gcd(l, T0) == 1, l
    for i, a in enumerate(moduli):  # distinct primes => coprime; check anyway
        for b in moduli[:i]:
            assert gcd(a, b) == 1
    units = []  # (qs, table)
    for l in moduli:
        pure = cert['clusters'].get(str(l), [])
        coup = [tuple(x) for x in cert['coupled'].get(str(l), [])]
        for q in pure:
            assert order2(q, spf) == l, (q, l)
        for q, d in coup:
            assert d > 1 and gcd(d, l) == 1 and order2(q, spf) == d * l, (q, d, l)
        qs = pure + [q for q, _ in coup]
        units.append((qs, cluster_table(l, pure, coup)))
    nfr = 0
    for q, d in cert['frac_units']:
        assert d > 1 and order2(q, spf) == d, (q, d)
        units.append(([q], Counter({F(1): q - d, F(d - 1, d): d}))); nfr += 1
    for g in cert['frac_mgroups']:
        assert len(g) >= 2
        ds = [order2(q, spf) for q in g]
        assert all(d > 1 for d in ds)
        units.append((g, group_table(g, ds)))
    with open(sys.argv[2], 'w') as f:
        f.write(f'{len(units)} {len(allq)}\n')
        # fractional units and groups first (small spread), clusters last
        for qs, tab in units[len(moduli):] + units[:len(moduli)]:
            emit(f, tab, check(tab, qs))
    Path(sys.argv[3]).write_text(' '.join(map(str, allq)) + '\n')
    print(f'primes {len(allq)} + base 35; moduli {len(moduli)}; frac {nfr}; groups {len(cert["frac_mgroups"])}; '
          f'units {len(units)}; all orders and tables checked', file=sys.stderr)


if __name__ == '__main__':
    main()
