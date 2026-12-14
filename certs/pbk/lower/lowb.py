"""Lower bound for the density of {p + b^k} by Tomar's Proposition 4.2 in base b (see the accompanying note).

Glue around `romlow` (built with the `base` parameter) and bound.py:
* primes table: every prime q < Y coprime to b with ord_q(b) <= H (sieve, no Phi_t factor tables: primes left
  out of the DP class are covered by theta, the worst-case tail), plus the primes of ELL;
* theta = R0up(b) - R0a_lo - R0b_lo, R0up(b) from `romlow r0up - X H LMAX THREADS b` (sum over odd squarefree m
  coprime to b; rigorous, outward rounded);
* kappa = C0 F_b P_l / (P ln b), F_b = prod_{odd p | b} (p-1)/(p-2); norm = (l/phi(l)) / (P ln b);
* vertices of the tail simplex in exact Fractions as bound.py.
With b = 2 and bound.py's primes table and R0 bound it reproduces bound.py (known-answer check, --b 2).

Usage: python3 lowb.py --b 3 --ell 5,7,13,... --r0up FRACTION [--primes FILE | --Y 1000000 --H 300] [--out OUT]
"""

import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import sympy

HERE = Path(__file__).resolve().parent
import bound

BIN = os.environ.get("ROMLOW", bound.BIN)


def ln_bounds(b: int, digits: int = 30) -> tuple[Fr, Fr]:
    """ln b enclosed by partial sums of 2 atanh((b-1)/(b+1)) and the geometric tail bound."""
    x = Fr(b - 1, b + 1)
    s, t, j = Fr(0), x, 0
    while True:
        term = 2 * t / (2 * j + 1)
        s += term
        tail = term * x * x / (1 - x * x)
        if tail < Fr(1, 10 ** (digits + 2)):
            break
        t *= x * x
        j += 1
    lo = Fr((s.numerator * 10**digits) // s.denominator, 10**digits)
    hi = Fr(-((-(s + tail).numerator * 10**digits) // (s + tail).denominator), 10**digits)
    return lo, hi


def rdown(x: Fr) -> float:
    f = float(x)
    return f if Fr(f) <= x else math.nextafter(f, 0.0)


def rup(x: Fr) -> float:
    f = float(x)
    return f if Fr(f) >= x else math.nextafter(f, math.inf)


def primes_table(b: int, ell: list[int], Y: int, H: int, path: Path) -> None:
    small = []
    for q in sympy.primerange(3, Y):
        if b % q == 0:
            continue
        t = int(sympy.n_order(b, q))
        if t <= H or q in ell:
            f = Fr(1, q - 2)
            small.append({"p": str(q), "t": t, "f_lo": rdown(f), "f_up": rup(f)})
    path.write_text(json.dumps({"small": small, "big": []}))
    print(f"[primes] b={b}: {len(small)} primes q < {Y} with ord <= {H} (+ ELL)", flush=True)


def romlow(cmd, inp, tag):
    bound.BIN = BIN
    return bound.romlow(cmd, inp, tag)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--b", type=int, required=True)
    ap.add_argument("--ell", required=True)
    ap.add_argument("--ind", default=None)
    ap.add_argument("--base", default=None)
    ap.add_argument("--lmax", type=int, default=3_000_000)
    ap.add_argument(
        "--r0up",
        required=True,
        help="rigorous upper bound for R0(b) (romlow r0up ... b), a fraction",
    )
    ap.add_argument("--primes", default=None)
    ap.add_argument("--Y", type=int, default=1_000_000)
    ap.add_argument("--H", type=int, default=300)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument(
        "--work-dir", type=Path, help="isolate engine inputs, outputs and generated prime tables"
    )
    a = ap.parse_args()
    b = a.b
    ell = sorted(int(x) for x in a.ell.split(","))
    if (
        b < 2
        or len(set(ell)) != len(ell)
        or not all(sympy.isprime(p) and p > 2 and b % p for p in ell)
    ):
        raise SystemExit("Expected b >= 2 and distinct odd primes coprime to b")
    ordm = {p: int(sympy.n_order(b, p)) for p in ell}
    per = bound.lcm(ordm.values())
    ind = (
        [q for q in sympy.primefactors(per) if q >= 7 and per % (q * q) != 0]
        if a.ind is None
        else [int(x) for x in a.ind.split(",") if x]
    )
    basel = [int(x) for x in a.base.split(",")] if a.base else None
    per, basel, core, indmap = bound.decompose(ell, ordm, ind, basel)
    tag = a.tag or f"b{b}_l{len(ell)}_{ell[-1]}_{per}"
    if a.work_dir:
        bound.HERE = str(a.work_dir.resolve())
    runs = (Path(bound.HERE) if a.work_dir else HERE) / "runs"
    os.makedirs(os.path.join(bound.HERE, "runs"), exist_ok=True)
    t0 = time.time()
    primes = Path(a.primes) if a.primes else runs / f"primes_b{b}_Y{a.Y}_H{a.H}.json"
    if not a.primes:
        primes.parent.mkdir(exist_ok=True)
        if a.work_dir or not primes.exists():
            primes_table(b, ell, a.Y, a.H, primes)
        have = {int(e["p"]) for e in json.loads(primes.read_text())["small"]}
        if (
            not set(ell) <= have
        ):  # the cache key omits ell: a prime of l outside (Y, H) would be missing
            primes_table(b, ell, a.Y, a.H, primes)
    tl = romlow(
        "tails",
        {"primes": str(primes), "ell": [str(p) for p in ell], "per": per, "lmax": a.lmax},
        tag,
    )
    divs = tl["divs"]
    r0up = Fr(a.r0up)
    r0tail = r0up - Fr(tl["r0a_lo"]) - Fr(tl["r0b_lo"])
    if r0tail <= 0:
        raise SystemExit("R0 upper bound must exceed the partial sums")
    bn = [math.ceil(Fr(x) * 2**bound.E) for x in tl["bg_up"]]
    ellp = math.prod(ell)
    phil = math.prod(p - 1 for p in ell)
    pell = math.prod(Fr(p - 1, p - 2) for p in ell)
    fb = math.prod((Fr(p - 1, p - 2) for p in sympy.primefactors(b) if p > 2), start=Fr(1))
    if b == 2:
        lnlo, lnhi = bound.LOG2_LO, bound.LOG2_HI
    else:
        lnlo, lnhi = ln_bounds(b)
    kap = bound.C0_UP * fb * pell / (per * lnlo)
    norm = Fr(ellp, phil) / (per * lnhi)
    print(
        f"[tails] b={b} PER {per} F_b {fb}: R0_a >= {tl['r0a_lo']:.9f}, R0_b >= {tl['r0b_lo']:.9f}, "
        f"theta <= {float(r0tail):.5e}, DP states {tl['dp_states']} ({time.time() - t0:.0f}s)",
        flush=True,
    )
    einp = {
        "base": [(p, ordm[p]) for p in basel],
        "core": [(p, ordm[p]) for p in core],
        "ind": {str(q): [(p, ordm[p]) for p in ps] for q, ps in indmap.items()},
        "divs": divs,
        "bf": [x / 2**bound.E for x in bn],
        "capk": float(bound.CAP * kap),
        "ptheta": float(per * r0tail),
    }
    if b != 2:
        einp["b"] = b
    print(f"[enum] base {basel} core {core} ind {indmap}", flush=True)
    en = romlow("enum", einp, tag)
    A1 = {int(j): int(x) for j, x in en["a1"].items()}
    SJ = {int(j): [int(x) for x in v] for j, v in en["sj"].items()}
    QJ = {j: Fr(sum(x * s for x, s in zip(bn, SJ[j])), 2**bound.E) for j in SJ}

    def vertex(gi):
        tot = Fr(0)
        for j, count in A1.items():
            h = 2 * norm / (j + 1)
            nu = norm / (j * (j + 1))
            q = QJ[j] + (divs[gi] * r0tail * SJ[j][gi] if gi is not None else 0)
            tot += h * count - nu * bound.CAP * kap * q
        return tot / ellp

    v0 = vertex(None)
    vmin, gmin = min((vertex(gi), divs[gi]) for gi in range(len(divs)))
    if not 0 < vmin <= v0:
        raise SystemExit(
            "Expected a positive vertex minimum no larger than the value at the origin"
        )
    print(
        f"[bound] b={b} alpha=0: {float(v0):.10f}; min over {len(divs) + 1} vertices {float(vmin):.10f} at g={gmin} "
        f"({time.time() - t0:.0f}s)"
    )
    res = {
        "b": b,
        "ell": ell,
        "per": per,
        "base": basel,
        "core": core,
        "ind": {str(q): v for q, v in indmap.items()},
        "lmax": a.lmax,
        "r0up": str(r0up),
        "fb": str(fb),
        "theta": float(r0tail),
        "v0": float(v0),
        "bound": float(vmin),
        "gmin": gmin,
        "bound_exact": str(vmin),
        "seconds": round(time.time() - t0, 1),
        "primes": str(primes),
    }
    if a.out:
        Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
