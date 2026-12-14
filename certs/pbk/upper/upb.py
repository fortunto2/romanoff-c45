"""Upper density bound for {p + b^k}, any base b: unit tables and the exact evaluation.

Bound (Erdos' obstruction argument, base b). Let W be the primes dividing b(b-1) and
c = prod_{q in W} (q-1)/q (the elementary bound: n = p + b^k avoids 0 mod q for q | b and
1 mod q for q | b-1). For a squarefree M coprime to W, T = lcm ord_q(b) over q | M,
    d(A) <= sum_{a mod M} min(c/M, nu(a) / (T phi(M) ln b)),
    nu(a) = #{r mod T : gcd(a - b^r, M) = 1}.
(For b = 2 this is the C45 bound with c = 1/2.) The base histogram of nu0 over the base primes
comes from dp_seed2 --base b. Every further prime q enters as a fractional unit (q, d = ord_q(b)),
or a cluster/group table from units.py: those tables depend on b only through the
orders, and the Jensen step behind them only on the concavity of min(c, .).

Subcommands
  units B BASE_PRIMES N OUT_UNITS OUT_PRIMES [PERIOD GSIZE DMAX]   one unit per prime q < N outside the
        base and W, or joint clusters/groups (see cmd_units)
  eval  B BASE_PRIMES HIST ATOMS PRIMES [12]   exact S (Fractions), printed rounded up at 40 digits
BASE_PRIMES is a comma list. Python is glue here: the per-prime loop of `units` (orders from an
spf table, one pass, seconds for N = 1e6) and the per-atom loop of `eval` (one bisect per atom on
an exact Fraction threshold) run once per certificate; the heavy kernels are dp_seed2 and romconv.
"""
import sys
from bisect import bisect_right
from fractions import Fraction as F
from math import lcm, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'checks' / 'laverdi-r8'))
from collections import Counter

from units import ONE, E, cluster_table, emit, group_table, spf_table


def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def ordb(b, q, spf=None):
    """ord_q(b) from the factorisation of q - 1."""
    if b % q == 0:
        raise ValueError(f"Base {b} divisible by {q}")
    n = m = q - 1
    ps = set()
    while m > 1:
        p = int(spf[m]) if spf is not None else prime_factors(m)[0]
        ps.add(p)
        while m % p == 0:
            m //= p
    for p in ps:
        while n % p == 0 and pow(b, n // p, q) == 1:
            n //= p
    if pow(b, n, q) != 1:
        raise ValueError(f"Invalid order {n} for {b} modulo {q}")
    return n


def cap(b):
    w = prime_factors(b * (b - 1))
    return w, prod(F(q - 1, q) for q in w)


def ln_lower(b, digits=60):
    """Rational lower bound for ln b: partial sums of 2 atanh((b-1)/(b+1)), floored."""
    x = F(b - 1, b + 1)
    s, t, j = F(0), x, 0
    while True:
        term = 2 * t / (2 * j + 1)
        s += term
        # tail < term * x^2 / (1 - x^2); stop when it is far below 10^-digits
        if term * x * x / (1 - x * x) < F(1, 10 ** (digits + 5)):
            break
        t *= x * x
        j += 1
    return F((s.numerator * 10 ** digits) // s.denominator, 10 ** digits)


def is_prime(n):
    return n > 1 and all(n % p for p in range(2, int(n ** 0.5) + 1))


def cmd_units(b, base, N, out_units, out_primes, period=1, gsize=1, dmax=0):
    """Every prime q < N outside the base and W becomes part of one unit:
    * cluster: all primes of the same prime order l with gcd(l, T0) = 1 (check-laverdi cluster_table, exact);
    * group (gsize > 1): primes of the same order d <= dmax, in chunks of gsize (group_table: one joint
      translation, keeps the overlap of their hit classes);
    * otherwise a fractional unit (value 1 on q - d residues, 1 - 1/d on d residues).
    Tables depend on b only through the orders; each is checked for mass and the Jensen mean."""
    w, _ = cap(b)
    T0 = lcm(period, *(ordb(b, q) for q in base))
    spf = spf_table(N)
    byd = {}
    for q in range(3, N):
        if spf[q] != q or q in base or q in w:
            continue
        d = ordb(b, q, spf)
        if d <= 1:
            raise ValueError(f"Unexpected order {d} for unit prime {q}")
        byd.setdefault(d, []).append(q)
    units = []  # (qs, table)
    for d, qs in sorted(byd.items()):
        if len(qs) > 1 and is_prime(d) and T0 % d:
            units.append((qs, cluster_table(d, qs, [])))
        elif gsize > 1 and len(qs) > 1 and d <= dmax:
            for i in range(0, len(qs), gsize):
                g = qs[i:i + gsize]
                units.append((g, group_table(g, [d] * len(g)) if len(g) > 1 else Counter({F(1): g[0] - d, F(d - 1, d): d})))
        else:
            units += [([q], Counter({F(1): q - d, F(d - 1, d): d})) for q in qs]
    added = [q for qs, _ in units for q in qs]
    with open(out_units, 'w') as f:
        f.write(f'{len(units)} {len(added)}\n')
        for qs, tab in units:
            mass = prod(qs)
            if sum(tab.values()) != mass or sum(v * n for v, n in tab.items()) != prod(q - 1 for q in qs):
                raise ValueError(f"Incorrect mass or Jensen mean for {qs}")
            emit(f, tab, mass)
    Path(out_primes).write_text(' '.join(map(str, added)) + '\n')
    ncl = sum(len(qs) > 1 for qs, _ in units)
    print(f'b={b} primes {len(added)} units {len(units)} joint {ncl} (q < {N}, base {len(base)} excluded, W={w})',
          file=sys.stderr)


def cmd_eval(b, base, hist, atoms_path, primes_path, period=1):
    """period: the interface modulus of dp_seed2 --groups/--hier (12): those modes count r mod
    lcm(orders, 12), so nu is scaled by the same factor as T0 and the bound is unchanged."""
    w, c = cap(b)
    if set(w) & set(base):
        raise ValueError("Base primes overlap obstruction primes")
    T0 = lcm(period, *(ordb(b, q) for q in base))
    M0 = prod(base)
    added = [int(x) for x in Path(primes_path).read_text().split()]
    P = base + added
    if len(set(P)) != len(P) or set(P) & set(w):
        raise ValueError("Duplicate or obstructed prime")
    lam = ln_lower(b)
    kappa = F(prod(P), T0 * prod(q - 1 for q in P)) / lam
    keys, c0, c1, tot = [], [0], [0], 0
    with open(hist) as f:
        for line in f:
            if line.startswith('# above'):
                tot += int(line.split()[3])  # classes above the cut: charged c
                continue
            nu, cnt = map(int, line.split())
            if not 0 <= nu <= T0 or cnt < 0 or (keys and nu <= keys[-1]):
                raise ValueError("Invalid or unsorted histogram")
            keys.append(nu)
            c0.append(c0[-1] + cnt)
            c1.append(c1[-1] + cnt * nu)
    if tot < 0 or c0[-1] + tot != M0:
        raise ValueError("Invalid histogram mass")
    A0 = A1 = Wt = rows = 0
    # summand min(c, kappa nu h / 2^E): below the threshold it is kappa nu h, else c
    tn, td = c.numerator * kappa.denominator << E, c.denominator * kappa.numerator
    with open(atoms_path) as f:
        nadd, nat = map(int, f.readline().split())
        if nadd != len(added):
            raise ValueError(f"Expected {len(added)} added primes, got {nadd}")
        for line in f:
            h, wt = map(int, line.split())
            if not 0 <= h <= ONE or wt < 0:
                raise ValueError("Invalid atom value or weight")
            rows += 1
            Wt += wt
            j = bisect_right(keys, tn // (td * h)) if h else len(keys)
            A0 += wt * c0[j]
            A1 += wt * h * c1[j]
    if rows != nat or Wt > ONE:
        raise ValueError("Invalid atom count or total weight")
    S = c * F(ONE * M0 - A0, ONE * M0) + kappa * F(A1, ONE * ONE * M0)
    q = -((-S.numerator * 10 ** 40) // S.denominator)
    print(f'b={b} c={c} T0={T0} base={len(base)} added={len(added)} atoms={nat} lost_weight={ONE - Wt}')
    print(f'S_up40 0.{str(q).zfill(40)}')
    print(f'gain_below_c {float(c - S):.6e}')
    return S


def main():
    cmd, b = sys.argv[1], int(sys.argv[2])
    base = [int(x) for x in sys.argv[3].split(',')]
    if cmd == 'units':
        cmd_units(b, base, int(sys.argv[4]), sys.argv[5], sys.argv[6], *(int(x) for x in sys.argv[7:10]))
    elif cmd == 'eval':
        cmd_eval(b, base, *sys.argv[4:7], *(int(x) for x in sys.argv[7:8]))
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
