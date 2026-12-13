"""End-to-end exact test of the profile pipeline on a small base: dp_seed2 sigma -> profconv phist -> job (apply + eval)
against brute force (Lemma 1, exact rationals).

Base: B groups {3,5} / {7,13} (T_B = 12), A group {29} (ord 28), T0 = 84, M0 = 39585.
Units: frac 11 (ord 10, g = 2), group {17, 257} (ords 8, 16, D = 16, g = 4) as profile vectors (or Jensen scalars);
frac 31 (ord 5, g = 1) as scalar atoms. Brute: every a0 mod M0 and every joint unit residue, nu over r mod T = 1680.
Pass: exact <= profile <= jensen (Fraction models, exact) at every scale; pipeline at K=20, Q=240 equals the Python
profile / Jensen models (Fractions) to 1e-12; pipeline at the run's K=12, Q=8 is not below the model (upper-sided).
Also: dp_seed2's seed histogram equals the brute nu0 histogram, and phist's own seed check passes.
Python here is glue plus a numpy brute; the kernels under test are dp_seed2 (C++) and profconv (Rust).
Usage: python3 -I e2e_small.py PROFCONV_BIN DP_SEED2_BIN WORKDIR
"""
import json
import subprocess
import sys
from collections import Counter
from fractions import Fraction as F
from math import lcm, prod
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'checks' / 'laverdi-r8'))
sys.path.insert(0, str(HERE))
from brute_profile import law, profile_counts
from units import group_table
from units51 import H, alpha_law, frac_vec, group_vec, o2

BG, AG = [[3, 5], [7, 13]], [[29]]
FRAC, GROUP, SCALAR = 11, [17, 257], 31
ONE = 1 << 62


def write_vec(path, tabs):
    with open(path, 'w') as f:
        f.write(f'{len(tabs)}\n')
        for t in tabs:
            Q = sum(t.values())
            f.write(f'{len(t)} u\n')
            f.writelines(f'{float(F(c) / Q)!r} ' + ' '.join(repr(float(x)) for x in v) + '\n' for v, c in t.items())


def unit_configs(qs):
    """Each prime q of order d: kill class c mod d (weight 1, c < d) or nothing (weight q - d); joint survivors mod T."""
    return [(q, o2(q)) for q in qs]


def brute_exact_hist(base, uq, T0, T):
    """Histogram {nu: weight} of nu(a) = #{r mod T survives}, over a0 mod M0 x unit residues (weights exact ints)."""
    M0 = prod(base)
    a = np.arange(M0, dtype=np.int64)
    S0 = np.zeros((M0, T0), bool)
    for r in range(T0):
        ok = np.ones(M0, bool)
        for q in base:
            ok &= (a - pow(2, r, q)) % q != 0
        S0[:, r] = ok
    sets, wset = np.unique(S0, axis=0, return_counts=True)
    lift = sets[:, np.arange(T) % T0].astype(np.float64)  # ns x T
    rr = np.arange(T)
    cfg = [(np.ones(T, bool), 1)]
    for q, d in uq:
        nx = []
        for u, w in cfg:
            nx.append((u, w * (q - d)))
            nx.extend((u & (rr % d != c), w) for c in range(d))
        cfg = nx
    U = np.array([u for u, _ in cfg], np.float64)
    wc = np.array([w for _, w in cfg], np.int64)
    nu = np.rint(U @ lift.T).astype(np.int64)  # ncfg x ns, exact (small ints)
    hist = Counter()
    wts = wc[:, None] * wset[None, :]
    for v, w in zip(nu.ravel().tolist(), wts.ravel().tolist()):
        hist[v] += w
    assert sum(hist.values()) == M0 * prod(q for q, _ in uq)
    return hist


def main():
    binp, dpb, work = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    work.mkdir(exist_ok=True)
    base = [q for G in BG + AG for q in G]
    T0 = lcm(*(o2(q) for q in base))
    M0 = prod(base)
    # dp_seed2 hier2: sigma cache + seed histogram
    args = [dpb, '--hier2', '--sigma-cache', str(work / 'sig.bin')]
    for i, G in enumerate(BG + AG):
        args += (['|'] if i == len(BG) else ['/'] if i else []) + list(map(str, G))
    seed = subprocess.run(args, check=True, capture_output=True, text=True).stdout
    (work / 'seed.txt').write_text(seed)
    seedh = {int(x.split()[0]): int(x.split()[1]) for x in seed.splitlines() if x and not x.startswith('#')}
    prof = profile_counts(base, T0)  # brute P_s(a0), s = r mod 4
    nu0 = Counter()
    for Pv, c in prof.items():
        nu0[sum(Pv)] += c
    assert seedh == dict(nu0), 'dp_seed2 seed histogram != brute nu0 histogram'
    # A law and phist
    al = alpha_law(AG[0])
    assert sum(al.values()) == prod(AG[0])
    (work / 'alaw.txt').write_text(f'{len(al)} {prod(AG[0])}\n' + ''.join(' '.join(map(str, v)) + f' {c}\n' for v, c in sorted(al.items())))
    subprocess.run([binp, 'phist', work / 'sig.bin', work / 'alaw.txt', work / 'seed.txt', '30', '240', '1', work / 'pc.bin'],
                   check=True, capture_output=True)
    # units
    d11, ds = o2(FRAC), [o2(q) for q in GROUP]
    vt = [frac_vec(FRAC, d11), group_vec(GROUP, ds)]
    st = [Counter({(F(1),) * H: FRAC - d11, (F(d11 - 1, d11),) * H: d11}),
          Counter({(v,) * H: c for v, c in group_table(GROUP, ds).items()})]
    d31 = o2(SCALAR)
    atoms = [(F(1), F(SCALAR - d31, SCALAR)), (F(d31 - 1, d31), F(d31, SCALAR))]
    # pipeline atoms: values rounded up, masses rounded down (missing mass is counted at 1/2)
    (work / 'atoms.txt').write_text(f'0 {len(atoms)}\n' + ''.join(f'{-((-h.numerator * ONE) // h.denominator)} {(m.numerator * ONE) // m.denominator}\n' for h, m in atoms))
    write_vec(work / 'vp.txt', vt)
    write_vec(work / 'vj.txt', st)
    uq = unit_configs([FRAC] + GROUP + [SCALAR])
    T = lcm(T0, *(d for _, d in uq))
    ex = brute_exact_hist(base, uq, T0, T)
    Mall = M0 * prod(q for q, _ in uq)
    phi = prod(q - 1 for q in base + [q for q, _ in uq])
    Lv, Ls = law(vt), law(st)
    bad = 0
    for lam in (F(693, 1000), F(3, 2), F(3), F(6)):
        kappa = F(Mall, T0 * phi) / lam
        s_ex = sum(c * min(F(1, 2), kappa * n * F(T0, T)) for n, c in ex.items()) / Mall
        mp = sum(c * w * m * min(F(1, 2), kappa * x * sum(p * y for p, y in zip(Pv, h)))
                 for Pv, c in prof.items() for h, w in Lv.items() for x, m in atoms) / M0
        mj = sum(c * w * m * min(F(1, 2), kappa * x * sum(Pv) * h[0])
                 for Pv, c in prof.items() for h, w in Ls.items() for x, m in atoms) / M0
        res = {}
        for name, vf in (('P', 'vp.txt'), ('J', 'vj.txt')):
            for k, q in ((20, 240), (12, 8)):
                o = json.loads(subprocess.run([binp, 'job', work / 'pc.bin', '0', '999999999', work / vf, work / 'atoms.txt',
                                               repr(float(kappa)), str(k), str(q)], check=True, capture_output=True, text=True).stdout)
                res[name, k] = 0.5 - 0.5 * o['a'] + o['b']
        # order checked exactly on the models; the pipeline must match its model (f64 noise ~1e-13)
        ok = (s_ex <= mp <= mj and float(s_ex) <= res['P', 20] + 1e-12 and abs(res['P', 20] - float(mp)) < 1e-12
              and abs(res['J', 20] - float(mj)) < 1e-12 and res['P', 12] >= float(mp) - 1e-15 and res['J', 12] >= float(mj) - 1e-15)
        bad += not ok
        print(f'lam={float(lam):5.3f} exact {float(s_ex):.15f}  profile model {float(mp):.15f} pipe {res["P", 20]:.15f} '
              f'(K12Q8 {res["P", 12] - float(mp):+.1e})  jensen model {float(mj):.15f} pipe {res["J", 20]:.15f}  '
              f'gain {float(mj - mp):.3e}  {"ok" if ok else "FAIL"}')
    print(f'seed histogram (dp_seed2) == brute nu0: ok; T0={T0} T={T} M0={M0}; failures {bad}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
