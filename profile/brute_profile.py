"""Brute-force check of the exact-profile lemma (units51.frac_vec / group_vec) on small configurations.

Exact:   sum_{a mod M} min(1/(2M), nu(a)/(T phi(M) lam)), nu(a) = #{r mod T : gcd(a - 2^r, M) = 1}.
Profile: (1/M0) sum_{a0} E_units min(1/2, kappa * sum_{s mod 4} P_s(a0) prod_u v_u(s)),
         P_s(a0) = #{r mod T0, r = s mod 4, r survives the base}  (4 | T0 required).
Jensen:  same with each unit's scalar table (Giraudin/LaVerdi averaging), P summed to nu0.
Must hold at every scale lam: exact <= profile <= jensen, all three means equal.
Usage: python3 -I brute_profile.py
"""
import sys
from collections import Counter
from fractions import Fraction as F
from math import lcm, prod
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'checks' / 'laverdi-r8'))
sys.path.insert(0, str(HERE))
from units import group_table
from units51 import H, frac_vec, group_vec, o2


def exact_counts(P, T):
    M = prod(P)
    a = np.arange(M, dtype=np.int64)
    nu = np.zeros(M, np.int64)
    for r in range(T):
        ok = np.ones(M, bool)
        for q in P:
            ok &= (a - pow(2, r, q)) % q != 0
        nu += ok
    return Counter(nu.tolist())


def profile_counts(base, T0):
    M0 = prod(base)
    a = np.arange(M0, dtype=np.int64)
    Ps = np.zeros((H, M0), np.int64)
    for r in range(T0):
        ok = np.ones(M0, bool)
        for q in base:
            ok &= (a - pow(2, r, q)) % q != 0
        Ps[r % H] += ok
    return Counter(map(tuple, Ps.T.tolist()))


def law(tables):
    out = Counter({(F(1),) * H: F(1)})
    for t in tables:
        Q = sum(t.values())
        nx = Counter()
        for h, w in out.items():
            for v, c in t.items():
                nx[tuple(x * y for x, y in zip(h, v))] += w * F(c) / Q
        out = nx
    return out


def run(base, frac, groups, lams):
    T0 = lcm(*(o2(q) for q in base))
    assert T0 % H == 0, 'profile mod 4 needs 4 | T0'
    vt, st, P = [], [], list(base)
    for q in frac:
        d = o2(q)
        vt.append(frac_vec(q, d))
        st.append(Counter({(F(1),) * H: q - d, (F(d - 1, d),) * H: d}))
        P.append(q)
    for g in groups:
        ds = [o2(q) for q in g]
        vt.append(group_vec(g, ds))
        st.append(Counter({(v,) * H: c for v, c in group_table(g, ds).items()}))
        P += g
    assert len(set(P)) == len(P)
    T = lcm(*(o2(q) for q in P))
    M, M0, phi = prod(P), prod(base), prod(q - 1 for q in P)
    ex = exact_counts(P, T)
    prof = profile_counts(base, T0)
    Lv, Ls = law(vt), law(st)
    bad = 0
    for lam in lams:
        kappa = F(M, T0 * phi) / lam
        lhs = sum(c * min(F(1, 2 * M), F(n) / (T * phi * lam)) for n, c in ex.items())
        mp = sum(c * w * min(F(1, 2), kappa * sum(p * x for p, x in zip(Pv, h)))
                 for Pv, c in prof.items() for h, w in Lv.items()) / M0
        mj = sum(c * w * min(F(1, 2), kappa * sum(Pv) * h[0])
                 for Pv, c in prof.items() for h, w in Ls.items()) / M0
        ok = lhs <= mp <= mj
        bad += not ok
        print(f'  lam={float(lam):6.3f}: exact {float(lhs):.12f} profile {float(mp):.12f} '
              f'jensen {float(mj):.12f} gain {float(mj - mp):.3e} {"ok" if ok else "VIOLATION"}')
    # means: exact = profile = jensen
    m_ex = sum(c * n for n, c in ex.items()) / F(M * T)
    m_p = sum(c * w * sum(p * x for p, x in zip(Pv, h)) for Pv, c in prof.items() for h, w in Lv.items()) / F(M0 * T0)
    m_j = sum(c * w * sum(Pv) * h[0] for Pv, c in prof.items() for h, w in Ls.items()) / F(M0 * T0)
    assert m_ex == m_p == m_j, (m_ex, m_p, m_j)
    return bad


def main():
    lams = [F(693, 1000), F(3, 2), F(3), F(6), F(12)]
    cfgs = [
        ('base 3,5 (T0=4); frac 17 (ord 8, g=4)', [3, 5], [17], []),
        ('base 3,5 (T0=4); frac 11 (ord 10, g=2), 13 (ord 12, g=4)', [3, 5], [11, 13], []),
        ('base 5 (T0=4); group 7,11 (3,10; D=30, g=2)', [5], [], [[7, 11]]),
        ('base 3,5 (T0=4); group 13,17 (12,8; D=24, g=4) + frac 7 (ord 3, scalar)', [3, 5], [7], [[13, 17]]),
        ('base 3,7,5 (T0=12); frac 11 (10), group 17,41 (8,20)', [3, 7, 5], [11], [[17, 41]]),
        ('base 17 (T0=8); frac 13 (12), 5 (4)', [17], [13, 5], []),
    ]
    bad = 0
    for name, base, fr, gr in cfgs:
        print(name)
        bad += run(base, fr, gr, lams)
    print('violations', bad)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
