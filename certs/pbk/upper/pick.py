"""Pick a base prime set for dp_seed2 --base b --hier, in the base-2 layout of certs/c45-51.

A prime q (not dividing b(b-1)) with d = ord_q(b) belongs to group P(d) = 2^max(v2(d)-2, 0) *
3^max(v3(d)-1, 0) * (part of d prime to 6): its orders beyond the interface Z/12. P = 1 is the core.
B groups meet in r mod 12; A groups (3 does not divide d) meet in r mod 4 (dp_seed2 hier mode).
Groups must have pairwise coprime P, so only q with P a prime power (or 1) are kept, and the
chosen P values are pairwise coprime. Within a group primes are ranked by 1/(q d), which is the
size of the second-moment term a prime adds (it hits with probability d/q and removes 1/d).

Usage: python3 -I pick.py B SPEC [QMAX]
  SPEC = "1:4,3:4,5:5,4:4|7:4,13:3"  (group P : how many primes; B groups before '|', A after)
Prints the dp_seed2 --hier arguments, the base list, and a plain-mode order (T0 on stderr).
"""
import sys
from math import lcm
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from upb import cap, ordb


def v(p, n):
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def group_of(d):
    rest = d
    for p in (2, 3):
        while rest % p == 0:
            rest //= p
    return 2 ** max(v(2, d) - 2, 0) * 3 ** max(v(3, d) - 1, 0) * rest


def pick(b, spec, qmax=200000):
    w, _ = cap(b)
    bpart, apart = spec.split('|') if '|' in spec else (spec, '')
    want = [(int(x.split(':')[0]), int(x.split(':')[1]), side) for side, part in (('B', bpart), ('A', apart))
            for x in part.split(',') if x]
    cands = {P: [] for P, _, _ in want}
    for q in range(3, qmax):
        if any(q % p == 0 for p in range(2, int(q ** 0.5) + 1)) or q in w:
            continue
        d = ordb(b, q)
        P = group_of(d)
        if P in cands:
            cands[P].append((1 / (q * d), q, d))
    groups = []
    for P, k, side in want:
        c = sorted((x for x in cands[P] if side == 'B' or x[2] % 3), reverse=True)[:k]
        groups.append((side, P, [(q, d) for _, q, d in c]))
    Ps = [P for _, P, _ in groups]
    for i, a in enumerate(Ps):
        for x in Ps[:i]:
            if lcm(a, x) != a * x:
                raise ValueError(f"Groups {a}, {x} are not coprime")
    return groups


def main():
    b, spec = int(sys.argv[1]), sys.argv[2]
    qmax = int(sys.argv[3]) if len(sys.argv) > 3 else 200000
    groups = pick(b, spec, qmax)
    args, base = [], []
    for i, (side, P, qs) in enumerate(groups):
        if i:
            args.append('|' if side == 'A' and groups[i - 1][0] == 'B' else '/')
        args += [str(q) for q, _ in qs]
        base += [q for q, _ in qs]
    T0 = lcm(*(d for _, _, qs in groups for _, d in qs))
    for side, P, qs in groups:
        print(f'# {side} P={P}: {qs}', file=sys.stderr)
    print(f'# T0={T0} n={len(base)}', file=sys.stderr)
    print(' '.join(args))
    print(','.join(map(str, base)))
    # plain-mode order: private parts largest first, so L drops early; the core last
    plain = [q for _, P, qs in sorted(groups, key=lambda g: -g[1]) for q, _ in qs]
    print(' '.join(map(str, plain)))


if __name__ == '__main__':
    main()
