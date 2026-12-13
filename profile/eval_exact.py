"""Exact (Fraction) evaluation of the Jensen baseline on the 24-prime DP base of c45-51, as evalS.py
(check-infinityspeed) with that base: S = E_a E_atoms min(1/2, kappa nu0(a) h). Cross-checks
profconv's f64 eval. Usage: python3 -I eval_exact.py SEED_HIST ATOMS PRIMES
"""
import sys
from bisect import bisect_right
from fractions import Fraction as F
from math import prod
from pathlib import Path

sys.path.insert(0, Path(__file__).resolve().parent.as_posix())
from units51 import BASE24

E = 62


def main():
    hist, atoms, primes = sys.argv[1:4]
    added = [int(x) for x in Path(primes).read_text().split()]
    P = BASE24 + added
    assert len(set(P)) == len(P)
    lam = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(60))
    kappa = F(prod(P), 65520 * prod(q - 1 for q in P)) / lam
    M0 = prod(BASE24)
    keys, c0, c1 = [], [0], [0]
    for line in Path(hist).read_text().splitlines():
        nu, c = map(int, line.split())
        keys.append(nu)
        c0.append(c0[-1] + c)
        c1.append(c1[-1] + c * nu)
    assert c0[-1] == M0
    A0 = A1 = 0
    with open(atoms) as f:
        f.readline()
        for line in f:
            h, w = map(int, line.split())
            t = (kappa.denominator << E) // (2 * kappa.numerator * h)
            j = bisect_right(keys, t)
            A0 += w * c0[j]
            A1 += w * h * c1[j]
    one = 1 << E
    S = F(one * M0 - A0, 2 * one * M0) + kappa * F(A1, one * one * M0)
    q = -((-S.numerator * 10 ** 30) // S.denominator)
    print('S_up30 0.' + str(q).zfill(30))


if __name__ == '__main__':
    main()
