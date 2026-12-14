"""Known-answer tests for upb.py: exact eval == brute sum without units, and >= brute with units
(Jensen only enlarges S). Brute: d <= sum_a min(c/M, nu(a)/(T phi(M) ln b)) over a mod M."""
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from math import gcd, lcm, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from upb import cap, ln_lower, ordb

DP = sys.argv[1]


def brute(b, P):
    _, c = cap(b)
    M, T = prod(P), lcm(*(ordb(b, q) for q in P))
    pw = [pow(b, r, M) for r in range(T)]
    k = F(1, T * prod(q - 1 for q in P)) / ln_lower(b)
    return sum(min(c / M, k * sum(gcd(a - x, M) == 1 for x in pw)) for a in range(M))


def run(b, base, N, extra=()):
    with tempfile.TemporaryDirectory() as tmp:
        return run_in(Path(tmp), b, base, N, extra)


def run_in(d, b, base, N, extra):
    (d / 'h').write_text(subprocess.run([DP, '--base', str(b), *map(str, base)], capture_output=True, text=True, check=True).stdout)
    bs = ','.join(map(str, base))
    subprocess.run([sys.executable, '-I', HERE / 'upb.py', 'units', str(b), bs, str(N), d / 'u', d / 'p', *extra], check=True, capture_output=True)
    # 12 mantissa bits need 6 MiB for the two dense arrays.
    at = subprocess.run(['romconv', '12'], input=(d / 'u').read_text(), capture_output=True, text=True, check=True).stdout
    (d / 'a').write_text(at)
    out = subprocess.run([sys.executable, '-I', HERE / 'upb.py', 'eval', str(b), bs, d / 'h', d / 'a', d / 'p'], capture_output=True, text=True, check=True).stdout
    s = out.split('S_up40 ')[1].split()[0]
    return F(s), [int(x) for x in (d / 'p').read_text().split()]


for b, base in [(2, [3, 5, 7]), (3, [5, 7, 13]), (5, [3, 7, 11]), (6, [7, 11, 13]), (7, [5, 11, 13]), (10, [7, 11, 13])]:
    s0, added = run(b, base, 3)
    e0 = brute(b, base)
    if added or not 0 <= s0 - e0 < F(1, 10 ** 38):
        raise ValueError((b, float(s0), float(e0)))
    s1, added = run(b, base, 18)
    e1 = brute(b, base + added)
    if s1 < e1:
        raise ValueError((b, float(s1), float(e1)))
    s2, added2 = run(b, base, 18, ('1', '3', '100'))
    if sorted(added2) != sorted(added):
        raise ValueError((b, added2, added))
    if not e1 <= s2 <= s1:
        raise ValueError((b, float(e1), float(s2), float(s1)))
    print(f'b={b} exact {float(e0):.12f} == eval; +{added}: brute {float(e1):.12f} <= jensen {float(s1):.12f}')
print('upb known-answer tests passed')
