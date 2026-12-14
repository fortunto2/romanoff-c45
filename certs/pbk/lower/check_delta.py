"""Independent interval check of the analytic tail delta in `romlow r0up` (delta_b in r0up.rs).

The Rust code evaluates the tail with f64 logarithms and a relative MARGIN of 1e-9 per stage. Here the same grid
(the f64 points y_k = (X-1) * 1.25^k and T_k = floor(2 sqrt(y_k)), built with the same IEEE operations; every grid
point is an exact binary rational) is kept, and every step is redone in mpmath interval arithmetic (mpmath.iv,
outward rounding at 60 digits). The grid conditions the tail lemmas use are checked on the exact values:
y_0 = X - 1, y_{k+1} - y_k > 1, the last point above 1e40, T_k integer >= 1 and nondecreasing, T_K^2 >= Y_K. The check passes
when the stored delta_blocks_up, delta_slices_up, delta_far_up and delta_up are at or above the upper ends of the
intervals.
The Python loop over roughly 420 grid points checks the Rust calculation independently in interval arithmetic.

usage: python check_delta.py r0/r0b3.json [...]
"""

import itertools
import json
import math
import sys
from fractions import Fraction

from mpmath import iv, mpf

iv.dps = 60
log, sqrt = iv.log, iv.sqrt


def check(path: str) -> bool:
    with open(path) as src:
        d = json.load(src)
    x, b = d["x"], d.get("b")
    if b is None:  # r0b{B}.json from `romlow r0up - X H LMAX THREADS B`; the base is in the file name
        b = int(path.rsplit("r0b", 1)[1].split(".")[0])
    mcop = iv.mpf(d["mcop_x_up"])  # the f64 upper bound from the run, converted exactly
    l3, two = (log(iv.mpf(2)), iv.mpf(2)) if b == 2 else (log(iv.mpf(b + 1)), iv.mpf(0))

    def c(u):
        return log(u) * (1 + 1 / (2 * log(u) ** 2))

    x0 = iv.mpf(x - 1)
    cl = log(x0) * (1 - 1 / (2 * log(x0) ** 2))
    kk = mcop / cl / (1 - 1 / (2 * iv.mpf(x) - 4))

    def f(u):
        return kk * c(u) / (u - 2)

    ys = [float(x - 1)]  # the f64 grid, exactly as the Rust loop builds it
    while ys[-1] <= 1e40:
        ys.append(ys[-1] * 1.25)
    tk = [math.floor(2.0 * math.sqrt(y)) for y in ys]
    if x - 1 < 286 or ys[0] != x - 1 or Fraction(ys[-1]) <= 10**40:
        raise ValueError("Invalid grid endpoints")
    if any(Fraction(v) - Fraction(u) <= 1 for u, v in itertools.pairwise(ys)):
        raise ValueError("Block width <= 1")
    # T_k is a free integer threshold per block; the lemmas need T_k >= 1, T_k nondecreasing (slice j covers every
    # block k >= j) and T_K >= sqrt(Y_K) at the last point (far term: t > T_K implies t^2 > Y_K)
    if not all(t >= 1 and t == int(t) for t in tk) or any(a > c for a, c in itertools.pairwise(tk)):
        raise ValueError("Invalid thresholds")
    if tk[-1] ** 2 < Fraction(ys[-1]):
        raise ValueError("T_K < sqrt(Y_K)")
    blocks = iv.mpf(0)
    for k in range(len(ys) - 1):
        dy = iv.mpf(ys[k + 1]) - iv.mpf(ys[k])
        blocks += f(iv.mpf(ys[k])) / tk[k] * 2 * dy / log(dy)
    slices = iv.mpf(0)
    cphi = iv.mpf(3) / 4 * iv.mpf(8) / 9 * iv.mpf(24) / 25 * iv.mpf(48) / 49
    for j in range(len(ys)):
        a, bb = (0 if j == 0 else tk[j - 1]), tk[j]
        h = log(iv.mpf(bb) / a) if a >= 1 else 1 + log(iv.mpf(bb))
        w = iv.mpf(bb - a)  # subtract as Python integers, including thresholds above 2^53
        lin = cphi * w + 210
        sphi = iv.mpf([min(lin.a, w.a), min(lin.b, w.b)])
        slices += f(iv.mpf(ys[j])) / (log(iv.mpf(ys[j])) / l3) * (sphi + two * h)
    yk = iv.mpf(ys[-1])
    far = kk * (1 + 3 / yk) * (2 * log(yk) + 6) / sqrt(yk) + kk * l3 * iv.mpf("1.004") / tk[-1]
    tot = blocks + slices + far
    ok = True
    for name, hp, st in [("blocks", blocks, d["delta_blocks_up"]), ("slices", slices, d["delta_slices_up"]),
                         ("far", far, d["delta_far_up"]), ("delta", tot, d["delta_up"])]:
        good = mpf(st) >= hp.b  # stored f64 value (exact) vs the interval's upper end
        ok &= good
        print(f"b={b} {name:6s} stored {st:.17e}  interval upper {iv.nstr(hp.b, 20)}  "
              f"margin {float(mpf(st) - hp.b):.3e}  {'ok' if good else 'FAIL'}")
    return ok


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    res = [check(p) for p in sys.argv[1:]]
    print("ALL OK" if all(res) else "FAILED")
    sys.exit(0 if all(res) else 1)
