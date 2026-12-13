"""Exact evaluation of Giraudin's Lemma 2 bound from a base histogram and an atom law of H.

Independent of InfinitySpeed's romanoff.py. Usage:
  python3 -I evalS.py HIST ATOMS N [added_primes_file]
"""
import sys
from bisect import bisect_right
from fractions import Fraction as F
from math import prod, lcm

BASE = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 61, 73, 89, 97, 109,
        113, 127, 137, 151, 157, 241, 257, 331, 397, 673, 683, 953, 1613, 2113, 2731, 8191]
E = 62


def order2(q):
    t, x = 1, 2 % q
    while x != 1:
        x = 2 * x % q
        t += 1
    return t


def odd_primes_below(n):
    ps = [2]
    for c in range(3, n, 2):
        r = int(c ** 0.5) + 1
        for p in ps[1:]:
            if p > r:
                ps.append(c)
                break
            if c % p == 0:
                break
        else:
            ps.append(c)
    return ps[1:]


def main():
    hist, atoms_path, N = sys.argv[1], sys.argv[2], int(sys.argv[3])
    T0 = lcm(*(order2(q) for q in BASE))
    assert T0 == 12252240
    M0 = prod(BASE)
    if len(sys.argv) > 4:
        added = [int(x) for x in open(sys.argv[4]).read().split()]
    else:
        added = [q for q in odd_primes_below(N) if q not in BASE]
    P = BASE + added
    assert len(set(P)) == len(P)
    lam = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(60))  # < log 2
    kappa = F(prod(P), T0 * prod(q - 1 for q in P)) / lam

    keys, c0, c1 = [], [0], [0]
    tot = 0
    with open(hist) as f:
        for line in f:
            if line.startswith('# above'):
                a = line.split()
                tot += int(a[3])  # count of classes above the cut; charged 1/2
                continue
            nu, c = map(int, line.split())
            keys.append(nu)
            c0.append(c0[-1] + c)
            c1.append(c1[-1] + c * nu)
    assert c0[-1] + tot == M0, 'histogram total != M0'

    with open(atoms_path) as f:
        nadd, nat = map(int, f.readline().split())
        assert nadd == len(added), (nadd, len(added))
        A0 = A1 = W = 0  # sum w*P0(t), sum w*h*P1(t), sum w
        rows = 0
        for line in f:
            h, w = map(int, line.split())
            rows += 1
            W += w
            # largest nu with kappa*nu*h/2^E <= 1/2
            t = (kappa.denominator << E) // (2 * kappa.numerator * h) if h else 10 ** 30
            j = bisect_right(keys, t)
            A0 += w * c0[j]
            A1 += w * h * c1[j]
    assert rows == nat and W <= 1 << E
    one = 1 << E
    S = F(one * M0 - A0, 2 * one * M0) + kappa * F(A1, one * one * M0)
    print('added', len(added), 'atoms', nat, 'lost_weight', one - W)
    # 40 digits, rounded up
    num, den = S.numerator, S.denominator
    q = -((-num * 10 ** 40) // den)
    print('S_up40 0.' + str(q).zfill(40))
    print('S < 0.489355130049283 :', S < F('0.489355130049283'))
    print('S < 0.489356157186869 :', S < F('0.489356157186869'))
    print('S < 0.489439341500339 :', S < F('0.489439341500339'))


if __name__ == '__main__':
    main()
