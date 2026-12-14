"""Check the analytic tail in r0up.rs using exact rational upper bounds.

The 337-point independent certificate check uses Python fractions, with SymPy's
sieve for a single shared check of the input product. No search or DP is rerun.
Only the grid choices use binary64 arithmetic. The estimates hold for any grid
satisfying the checked hypotheses, regardless of how sqrt selected the thresholds.
"""

import itertools
import json
import math
import sys
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from sympy import sieve

SCALE = 1 << 120
X = 30_000_000
BASES = (2, 3, 5, 6, 7, 10)


def ceil_grid(x):
    return F(-(-x.numerator * SCALE // x.denominator), SCALE)


def small_log(x):
    """For 1 <= x <= 2, z = (x-1)/(x+1) <= 1/3. After n terms the
    remainder is at most 2 z^(2n+1) / ((2n+1)(1-z^2)) by geometric summation.
    """
    if not 1 <= x <= 2:
        raise ValueError("log argument outside reduced range")
    z = F(x - 1, x + 1)
    zz = z * z
    term, partial = 2 * z, F(0)
    for j in range(40):
        partial += term / (2 * j + 1)
        term *= zz
    upper = partial + term / (81 * (1 - zz))
    return -ceil_grid(-partial), ceil_grid(upper)


LOG2 = small_log(2)


@cache
def log_bounds(x):
    x = F(x)
    if x < 1:
        raise ValueError("expected log argument >= 1")
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 1 << k:
        k -= 1
    lo, hi = small_log(x / (1 << k))
    return lo + k * LOG2[0], hi + k * LOG2[1]


def sqrt_bounds(x):
    n = math.isqrt(x.numerator * SCALE**2 // x.denominator)
    return F(n, SCALE), F(n + 1, SCALE)


@cache
def odd_product_up():
    # Round each positive factor multiplication up to a multiple of 2^-120.
    value = SCALE
    for p in sieve.primerange(3, X):
        value += (value + p - 3) // (p - 2)
    return F(value, SCALE)


def grid(x):
    if x - 1 < 286:
        raise ValueError("X-1 below Rosser-Schoenfeld threshold")
    ys = [float(x - 1)]
    while ys[-1] <= 1e40:
        ys.append(ys[-1] * 1.25)
    thresholds = [math.floor(2 * math.sqrt(y)) for y in ys]
    ys = list(map(F, ys))
    if ys[0] != x - 1 or ys[-1] <= 10**40 or any(v - u <= 1 for u, v in itertools.pairwise(ys)):
        raise ValueError("Invalid grid endpoints or block width <= 1")
    if any(type(t) is not int or t < 1 for t in thresholds):
        raise ValueError("Expected positive integer thresholds")
    if any(a > b for a, b in itertools.pairwise(thresholds)) or thresholds[-1] ** 2 < ys[-1]:
        raise ValueError("Thresholds decrease or T_K^2 < Y_K")
    return ys, thresholds


def delta(x, b, mcop):
    ys, tk = grid(x)
    l3 = log_bounds(2 if b == 2 else b + 1)[1]
    cphi = math.prod(F(p * p - 1, p * p) for p in (2, 3, 5, 7))
    lx = log_bounds(ys[0])[0]
    cl = lx - 1 / (2 * lx)
    kk = mcop / cl / (1 - F(1, 2 * x - 4))
    blocks = slices = F(0)
    for j, (y, t) in enumerate(zip(ys, tk)):
        lo, hi = log_bounds(y)
        # c(y) = log y + 1/(2 log y). Bound numerator and reciprocal separately.
        f = kk * (hi + 1 / (2 * lo)) / (y - 2)
        if j + 1 < len(ys):
            dy = ys[j + 1] - y
            blocks += ceil_grid(f * 2 * dy / (t * log_bounds(dy)[0]))
        a = tk[j - 1] if j else 0
        width = t - a
        sphi = min(width, cphi * width + 210)
        if b == 2:
            h = log_bounds(F(t, a))[1] if a else 1 + log_bounds(t)[1]
            sphi += 2 * h
        slices += ceil_grid(f * l3 * sphi / lo)
    y = ys[-1]
    far = kk * (1 + 3 / y) * (2 * log_bounds(y)[1] + 6) / sqrt_bounds(y)[0]
    far += kk * l3 * F(1004, 1000) / tk[-1]
    return {
        "delta_blocks_up": blocks,
        "delta_slices_up": slices,
        "delta_far_up": far,
        "delta_up": blocks + slices + far,
    }


def check(path):
    d = json.loads(path.read_text())
    b = int(path.stem.removeprefix("r0b"))
    if (
        b not in BASES
        or d.get("b", b) != b
        or d["ell"] != []
        or (d["x"], d["h"], d["lmax"]) != (X, 300, 3_000_000)
    ):
        raise SystemExit(f"{path}: unexpected R0 inputs")
    # Each odd q | b removes its factor (q-1)/(q-2) from the full product.
    required = odd_product_up()
    for q in (3, 5, 7):
        if b % q == 0:
            required *= F(q - 2, q - 1)
    mcop = F(d["mcop_x_up"])
    if mcop < required:
        raise SystemExit(f"{path}: mcop_x_up below independent product bound")
    bounds = delta(X, b, mcop)
    bounds["total_up"] = sum(
        F(d[k]) for k in ("alpha_up", "stop_up", "beta_up", "gamma_up", "delta_up")
    )
    for key, upper in bounds.items():
        if F(d[key]) < upper:
            raise SystemExit(f"{path}: {key} below rational upper bound")
    margin = F(d["delta_up"]) - bounds["delta_up"]
    print(
        f"b={b} product, blocks, slices, far, delta and total OK (delta margin {float(margin):.5e})"
    )


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: check_delta_rational.py r0/r0b*.json")
    for arg in sys.argv[1:]:
        check(Path(arg))
