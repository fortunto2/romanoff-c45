"""Interval check of the analytic tail delta (engine/src/r0up.rs, fn delta) for the two saved results: r0up.json (all m)
and bg.json (m coprime to L_4S). The block grid and the cutoffs T_k are rebuilt exactly as binary64 computes them; every
other quantity is enclosed with mpmath.iv at 256 bits and exactly checked logarithms, with no margin. Each saved value
must be at least the interval's upper end. Needs Python 3.10+ and mpmath."""

import json
import math
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path

from mpmath import iv, mp

mp.prec = iv.prec = 256
TC = 2.0  # r0up.rs:71
HERE = Path(__file__).resolve().parent
FIELDS = ("delta_blocks_up", "delta_slices_up", "delta_far_up", "delta_up")


def point(x):
    """Import an integer or a binary64 value without a decimal round trip."""
    n, d = x.as_integer_ratio()
    return iv.mpf(n) / d


def endpoint(interval, side):
    """Recover a finite mpmath endpoint as an exact rational."""
    sign, man, exp, bits = interval._mpi_[side]
    assert bits >= 0
    return Q(-man if sign else man) * Q(2) ** exp


def decimal(q, rounding=ROUND_CEILING, digits=32):
    with localcontext() as ctx:
        ctx.prec = digits
        ctx.rounding = rounding
        return format(Decimal(q.numerator) / Decimal(q.denominator), "E")


# Independently check that each iv.ln encloses the log of its exact argument.
# For 1 <= v <= 2, z=(v-1)/(v+1) <= 1/3. Sum the first 110 terms of
# 2 atanh(z) in outward-rounded fixed point. The tail is < 2^-320.
SCALE = 1 << 320
assert 3 * SCALE < 221 * 3**221  # 2/(1-z^2) <= 9/4 < 3


def log_mantissa(v):
    assert 1 <= v <= 2
    z = (v - 1) / (v + 1)
    p, q = z.numerator, z.denominator
    lo = SCALE * p // q
    hi = -(-SCALE * p // q)
    lower = upper = 0
    for odd in range(1, 221, 2):
        lower += 2 * lo // odd
        upper += -(-2 * hi // odd)
        lo = lo * p**2 // q**2
        hi = -(-hi * p**2 // q**2)
    return lower, upper + 1


LOG2 = log_mantissa(Q(2))


def log(n, d=1):
    arg = Q(n) / d
    result = iv.ln(point(n) / d)
    k = arg.numerator.bit_length() - arg.denominator.bit_length()
    k -= int(arg < 2**k)
    assert k >= 0
    lo, hi = log_mantissa(arg / 2**k)
    assert endpoint(result, 0) * SCALE <= lo + k * LOG2[0]
    assert endpoint(result, 1) * SCALE >= hi + k * LOG2[1]
    return result


def grid(x):
    ys = [float(x - 1)]
    while ys[-1] <= 1e40:
        y = ys[-1]
        yn = y * 1.25
        assert Q(yn) == Q(float(Q(y) * 5 / 4))
        assert Q(yn - y) == Q(yn) - Q(y)
        ys.append(yn)
    ts = []
    for y in ys:
        root = math.sqrt(y)
        # Strictly between the squared midpoints, so no rounding tie.
        assert (Q(math.nextafter(root, 0)) + Q(root)) ** 2 < 4 * Q(y)
        assert (Q(math.nextafter(root, math.inf)) + Q(root)) ** 2 > 4 * Q(y)
        t = math.floor(TC * root)
        assert float(t) == t
        ts.append(t)
    assert all(111 * a < 100 * b < 112 * a for a, b in pairwise(ts))
    assert ts[-1] ** 2 >= Q(ys[-1])
    changed = sum(t != math.isqrt(int(4 * Q(y))) for y, t in zip(ys, ts))
    print(
        f"{len(ys) - 1} blocks, {len(ts)} slices, Y_K={ys[-1]:.0f}, "
        f"T_0={ts[0]}, T_K={ts[-1]}, floors differing from real={changed}"
    )
    return ys, ts


def delta(x, mcop, ys, ts):
    """Real formula for the frozen grid. No padding or final next_up."""
    logs = [log(y) for y in ys]
    ln2 = log(2)
    l0 = logs[0]
    cl = l0 * (1 - 1 / (2 * l0 * l0))
    kk = point(mcop) / cl / (1 - 1 / (2 * point(x) - 4))

    def f(i):
        ell = logs[i]
        c = ell * (1 + 1 / (2 * ell * ell))
        return kk * c / (point(ys[i]) - 2)

    blocks = point(0)
    for k in range(len(ys) - 1):
        dy = ys[k + 1] - ys[k]
        blocks += f(k) / ts[k] * 2 * point(dy) / log(dy)

    slices = point(0)
    cphi = point(3) / 4 * (point(8) / 9) * (point(24) / 25) * (point(48) / 49)
    for j, b in enumerate(ts):
        a = ts[j - 1] if j else 0
        h = log(b, a) if a else 1 + log(b)
        width = point(b - a)
        candidate = cphi * width + 210
        assert candidate < width or candidate >= width
        sphi = min(candidate, width)
        slices += f(j) / (logs[j] / ln2) * (sphi + 2 * h)

    yk = point(ys[-1])
    root = iv.sqrt(yk)
    assert endpoint(root, 0) ** 2 <= Q(ys[-1]) <= endpoint(root, 1) ** 2
    far = kk * (1 + 3 / yk) * (2 * logs[-1] + 6) / root + kk * ln2 * (point(251) / 250) / ts[-1]
    return blocks, slices, far, blocks + slices + far


def check(name, data, ys, ts):
    x, mcop = data["x"], data["mcop_x_up"]
    print(f"\n{name}  x={x}, mcop_x_up={mcop!r} ({mcop.hex()})")
    values = delta(x, mcop, ys, ts)
    margin = Q(1.0 + 1e-9)

    # Exact padded formula, accounting for the different paths through delta.
    def padded(side):
        b, s, f, _ = (endpoint(v, side) for v in values)
        return b * margin**3, s * margin**3, f * margin**2, (b + s) * margin**4 + f * margin**3

    print("field  iv_upper(ceil)  Rust  slack(floor)  abs_padded_rel_error(ceil)")
    slacks = []
    for key, value, low, high in zip(FIELDS, values, padded(0), padded(1), strict=True):
        upper = endpoint(value, 1)
        rust = Q(data[key])
        slack = (rust - upper) / upper
        error = max(abs(rust / bound - 1) for bound in (low, high))
        print(
            key,
            decimal(upper),
            repr(data[key]),
            decimal(slack, ROUND_FLOOR, 15),
            decimal(error, digits=6),
        )
        assert 0 < endpoint(value, 0) <= upper <= rust, key
        assert upper - endpoint(value, 0) < upper / 2**240
        slacks.append(slack)
    return min(slacks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all enclosure checks are enabled.")
    all_m = json.loads((HERE / "r0up.json").read_text())
    cop = json.loads((HERE / "bg.json").read_text())["r0up"]
    assert all_m["x"] == cop["x"] == 10_000_000_000
    grid_data = grid(all_m["x"])
    minimum = min(check("r0up.json", all_m, *grid_data), check("bg.json", cop, *grid_data))
    print("\nPASS. Minimum relative slack >=", decimal(minimum, ROUND_FLOOR, 15))
