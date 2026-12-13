"""Known-answer test of profconv apply + eval against the exact profile model (Fractions) of brute_profile.

Small base, a few vector units: exact model value vs profconv with fine cells (K=24, Q=240) and with the
cells of the real run (K=12, Q=8). Also the scalar (Jensen) tables through the same path.
Usage: python3 -I test_pipeline.py PROFCONV_BIN WORKDIR
"""
import struct
import subprocess
import sys
from collections import Counter
from fractions import Fraction as F
from math import lcm, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'checks' / 'laverdi-r8'))
sys.path.insert(0, str(HERE))
from brute_profile import law, profile_counts
from units import group_table
from units51 import H, frac_vec, group_vec, o2


def write_f64s(path, rows, width):
    with open(path, 'wb') as f:
        f.write(struct.pack('<QQ', len(rows), width))
        f.writelines(struct.pack('<' + 'd' * width, *map(float, r[:width])) for r in rows)


def write_vec(path, tabs):
    with open(path, 'w') as f:
        f.write(f'{len(tabs)}\n')
        for t in tabs:
            Q = sum(t.values())
            f.write(f'{len(t)} u\n')
            f.writelines(f'{float(F(c) / Q)!r} ' + ' '.join(repr(float(x)) for x in v) + '\n' for v, c in t.items())


def main():
    binp, work = sys.argv[1], Path(sys.argv[2])
    work.mkdir(exist_ok=True)
    base, frac, groups = [3, 5, 7, 13, 17], [11, 41, 37], [[19, 73], [29, 43]]
    T0 = lcm(*(o2(q) for q in base))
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
    M0 = prod(base)
    prof = profile_counts(base, T0)
    phi = prod(q - 1 for q in P)
    kappa = F(prod(P), T0 * phi) / F(3, 2)  # a scale where the cap binds for part of the mass
    write_f64s(work / 'p.bin', [(F(c, M0),) + Pv for Pv, c in prof.items()], 5)
    (work / 'k.txt').write_text(f'{float(kappa)!r}\n')
    (work / 'x.txt').write_text(f'0 1\n{1 << 62} {1 << 62}\n')
    for name, tabs in (('profile', vt), ('jensen', st)):
        L = law(tabs)
        exact = sum(c * w * min(F(1, 2), kappa * sum(p * x for p, x in zip(Pv, h)))
                    for Pv, c in prof.items() for h, w in L.items()) / M0
        write_vec(work / 'v.txt', tabs)
        out = [f'{name}: exact {float(exact):.15f}']
        for k, q in ((24, 240), (12, 8)):
            subprocess.run([binp, 'apply', work / 'p.bin', work / 'v.txt', str(k), str(q), work / 'y.bin', '3'],
                           check=True, capture_output=True)
            r = subprocess.run([binp, 'eval', work / 'y.bin', work / 'x.txt', work / 'k.txt'],
                               check=True, capture_output=True, text=True).stdout.split()[1]
            out.append(f'K={k},Q={q}: {float(r):.15f} (diff {float(r) - float(exact):+.2e})')
        print('  '.join(out))


if __name__ == '__main__':
    main()
