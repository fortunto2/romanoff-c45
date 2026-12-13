"""Unit tables for the exact-profile measurement on the 51-prime base (c45-51), LaVerdi-style units.

Base of the DP: the 24 primes of certs/c45-51 (T0 = 65520). Added primes = every unit of LaVerdi's
cert_r8.json (clusters, coupled, fractional units, mixed groups) + the c45-51 cluster l = 11 {23, 89}
+ his 9 base primes outside our 51 (137, 331, ...) as fractional units. That is exactly our 51 primes
plus his 21,235 added primes minus the 25 he shares with our clusters.

Each unit gets
  * a scalar table (Giraudin/LaVerdi averaging, as units.py), and, when the unit's order shares a factor
    with 4 (g = gcd(D, 4) > 1),
  * a vector table over r mod 4 (exact base profile): the hit exponent / translation t keeps t mod g
    exact, only the lift inside its class is averaged. For r in class s mod 4 the killed mass is
    g/D * |K cap (s - c + gZ)| with c = t mod g uniform. Mean over c = the scalar table (checked).
Vector-capable units are ranked by their profile contrast sum_w w * var_s(v).

Outputs into OUT_DIR:
  scalar_all.txt                 all units scalar (romconv input), baseline
  primes.txt                     added primes
  alaw.txt                       A side law on Z/4 ("b0 b1 b2 b3 count"), M_A on the first line
  kappa.txt                      kappa as a decimal, 40 digits, rounded up
  for each N in --top:  rest_N.txt (scalar part: all units except the top N vector units),
                        vec_N.txt (top N vector tables, f64), vecJ_N.txt (same units, scalar as vectors)
Usage: python3 -I units51.py CERT.json OUT_DIR N1 [N2 ...]
"""
import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm, prod
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'checks' / 'laverdi-r8'))
from units import check, cluster_table, emit, group_table, order2, spf_table

BASE24 = [3, 7, 5, 13, 37, 109, 19, 73, 31, 11, 41, 61, 151, 17, 257, 97, 241, 29, 113, 43, 127, 8191, 53, 157]
AGROUPS = [[29, 113, 43, 127], [8191, 53, 157]]
H = 4


def frac_vec(q, d):
    g = gcd(d, H)
    out = Counter({(F(1),) * H: q - d})
    for c in range(g):
        v = tuple(F(1) - (F(g, d) if (s - c) % g == 0 else 0) for s in range(H))
        out[v] += d // g
    return out


def group_vec(qs, ds):
    """Like units.group_table, but keeps t mod g of the translation exact."""
    D = lcm(*ds)
    g = gcd(D, H)
    k = len(qs)
    out = Counter()
    r = np.arange(D)
    for mask in range(1, 1 << k):
        Hh = [i for i in range(k) if mask >> i & 1]
        miss = prod(qs[i] - ds[i] for i in range(k) if not mask >> i & 1)
        h0 = Hh[0]
        cos0 = np.zeros(D, bool)
        cos0[0::ds[h0]] = True
        rest = Hh[1:]
        grids = np.meshgrid(*[np.arange(ds[i]) for i in rest], indexing='ij') if rest else []
        tuples = np.stack([gg.ravel() for gg in grids], 1) if rest else np.zeros((1, 0), np.int64)
        for t in tuples:
            K = cos0.copy()
            for i, a in zip(rest, t):
                K |= (r % ds[i]) == a
            Kj = [int(K[j::g].sum()) for j in range(g)]
            # uniform hit tuples = (tuple with a_h0 = 0) x (t uniform in Z/D), each tuple D/d_h0 times;
            # weight miss*d_h0 per base tuple, split equally over the g classes c = t mod g
            for c in range(g):
                v = tuple(F(1) - F(g * Kj[(s - c) % g], D) for s in range(H))
                out[v] += F(miss * ds[h0], g)
    out[(F(1),) * H] += prod(q - d for q, d in zip(qs, ds))
    return out


def vec_check(vt, st, qs):
    Q = prod(qs)
    assert sum(vt.values()) == Q, 'vec mass'
    # collapse to the scalar law: mean over s of each vector is NOT the scalar value; the scalar table is
    # the mean over c. Check the first moment per coordinate equals the scalar mean.
    m = sum(v * c for v, c in st.items())
    for s in range(H):
        assert sum(v[s] * c for v, c in vt.items()) == m, 'vec mean'
    return Q


def contrast(vt, Q):
    tot = 0.0
    for v, c in vt.items():
        fv = [float(x) for x in v]
        mu = sum(fv) / H
        tot += c / Q * sum((x - mu) ** 2 for x in fv)
    return tot


def alpha_law(G):
    ds = [o2(q) for q in G]
    L = lcm(*ds)
    st = Counter({frozenset(): 1})
    for q, d in zip(G, ds):
        nx = Counter()
        for K, c in st.items():
            nx[K] += c * (q - d)
            for s in range(d):
                nx[K | frozenset(range(s, L, d))] += c
        st = nx
    out = Counter()
    for K, c in st.items():
        out[tuple(sum(1 for r in range(s, L, H) if r not in K) for s in range(H))] += c
    return out


def o2(q):
    t, x = 1, 2 % q
    while x != 1:
        x, t = 2 * x % q, t + 1
    return t


def build(cert):
    """[(name, qs, scalar_table, vec_table or None)] for every added unit."""
    allq = ([q for v in cert['clusters'].values() for q in v]
            + [q for v in cert['coupled'].values() for q, _ in v]
            + [q for q, _ in cert['frac_units']] + [q for g in cert['frac_mgroups'] for q in g])
    extra = [q for q in cert['base'] if q not in BASE24 and q not in (23, 89)]
    N = max(allq) + 1
    spf = spf_table(N)
    units = []
    moduli = sorted(set(map(int, cert['clusters'])) | set(map(int, cert['coupled'])))
    T0 = lcm(*(o2(q) for q in BASE24))
    assert T0 == 65520
    for l in [11] + moduli:
        assert gcd(l, T0) == 1
        pure = [23, 89] if l == 11 else cert['clusters'].get(str(l), [])
        coup = [] if l == 11 else [tuple(x) for x in cert['coupled'].get(str(l), [])]
        for q in pure:
            assert order2(q, spf) == l
        for q, d in coup:
            assert d > 1 and gcd(d, l) == 1 and order2(q, spf) == d * l
        qs = pure + [q for q, _ in coup]
        units.append((f'cluster{l}', qs, cluster_table(l, pure, coup), None))
    for q, d in [tuple(x) for x in cert['frac_units']] + [(q, o2(q)) for q in extra]:
        assert d > 1 and order2(q, spf) == d
        st = Counter({F(1): q - d, F(d - 1, d): d})
        units.append((f'frac{q}', [q], st, frac_vec(q, d) if d % 2 == 0 else None))
    for g in cert['frac_mgroups']:
        ds = [order2(q, spf) for q in g]
        D = lcm(*ds)
        gq, gd = g, ds
        st = group_table(gq, gd)
        vt = group_vec(gq, gd) if gcd(D, H) > 1 else None
        units.append(('group' + '-'.join(map(str, g)), gq, st, vt))
    allp = [q for _, qs, _, _ in units for q in qs]
    assert len(set(allp)) == len(allp) and not set(allp) & set(BASE24)
    return units, allp


def main():
    cert_path, out = Path(sys.argv[1]), Path(sys.argv[2])
    tops = [int(x) for x in sys.argv[3:]]
    out.mkdir(parents=True, exist_ok=True)
    cache = out / 'units.pkl'
    if cache.exists():
        units, allp = pickle.loads(cache.read_bytes())
    else:
        units, allp = build(json.loads(cert_path.read_text()))
        cache.write_bytes(pickle.dumps((units, allp)))
    # checks: masses, Jensen means, vec means
    for name, qs, st, vt in units:
        check(st, qs)
        if vt is not None:
            vec_check(vt, st, qs)
    (out / 'primes.txt').write_text(' '.join(map(str, allp)) + '\n')
    lam = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(60))
    P = BASE24 + allp
    kappa = F(prod(P), 65520 * prod(q - 1 for q in P)) / lam
    (out / 'kappa.txt').write_text(f'{-((-kappa.numerator * 10**40) // kappa.denominator)}e-40\n')
    # A law on Z/4
    a1, a2 = alpha_law(AGROUPS[0]), alpha_law(AGROUPS[1])
    alaw = Counter()
    for x, cx in a1.items():
        for y, cy in a2.items():
            alaw[tuple(p * q for p, q in zip(x, y))] += cx * cy
    MA = prod(q for G in AGROUPS for q in G)
    assert sum(alaw.values()) == MA
    with open(out / 'alaw.txt', 'w') as f:
        f.write(f'{len(alaw)} {MA}\n')
        f.writelines(' '.join(map(str, v)) + f' {c}\n' for v, c in sorted(alaw.items()))

    def write_scalar(path, sel):
        with open(path, 'w') as f:
            f.write(f'{len(sel)} {len(allp)}\n')
            # small-spread units first, clusters last (as units.py)
            for name, qs, st, vt in sorted(sel, key=lambda u: u[0].startswith('cluster')):
                emit(f, st, prod(qs))

    def write_vec(path, sel, jensen):
        with open(path, 'w') as f:
            f.write(f'{len(sel)}\n')
            for name, qs, st, vt in sel:
                Q = prod(qs)
                tab = {(v,) * H: c for v, c in st.items()} if jensen else vt
                f.write(f'{len(tab)} {name}\n')
                f.writelines(f'{float(F(c) / Q)!r} ' + ' '.join(repr(float(x)) for x in v) + '\n' for v, c in sorted(tab.items()))

    write_scalar(out / 'scalar_all.txt', units)
    vecs = sorted([u for u in units if u[3] is not None], key=lambda u: -contrast(u[3], prod(u[1])))
    with open(out / 'contrast.txt', 'w') as f:
        for name, qs, st, vt in vecs:
            f.write(f'{name} {contrast(vt, prod(qs)):.6e}\n')
    for n in tops:
        top = vecs[:n]
        ids = {id(u) for u in top}
        write_scalar(out / f'rest_{n}.txt', [u for u in units if id(u) not in ids])
        write_vec(out / f'vec_{n}.txt', top, False)
        write_vec(out / f'vecJ_{n}.txt', top, True)
    print(f'units {len(units)}, added primes {len(allp)}, vector-capable {len(vecs)}, A law {len(alaw)}; '
          f'tops {tops}', file=sys.stderr)


if __name__ == '__main__':
    main()
