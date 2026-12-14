"""Constants and helpers from the base-2 lower-bound driver used by lowb.py."""
import json
import math
import os
import subprocess
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "engine", "target", "release", "romlow")
CAP = Fr(8)
C0_UP = Fr(66016181584686958, 10**17)
LOG2_LO = Fr(693147180559945309, 10**18)
LOG2_HI = Fr(693147180559945310, 10**18)
E = 48


def romlow(cmd: str, inp: dict, tag: str) -> dict:
    fi = os.path.join(HERE, "runs", f"{tag}.{cmd}.in.json")
    fo = os.path.join(HERE, "runs", f"{tag}.{cmd}.out.json")
    json.dump(inp, open(fi, "w"))
    subprocess.run([BIN, cmd, fi, fo], check=True)
    return json.load(open(fo))


def lcm(xs):
    out = 1
    for x in xs:
        out = out * x // math.gcd(out, x)
    return out


def decompose(ell, ordm, ind, base):
    """IND primes q split off r mod q; core = primes whose order has no IND factor; base = core primes with small P0."""
    per = lcm(ordm[p] for p in ell)
    indmap = {q: [p for p in ell if ordm[p] % q == 0] for q in ind}
    for q, ps in indmap.items():
        if not ps:
            raise ValueError(f"IND {q} without primes")
        if per % (q * q) == 0:
            raise ValueError(f"{q}^2 divides PER")
    in_ind = [p for ps in indmap.values() for p in ps]
    if len(in_ind) != len(set(in_ind)):
        raise ValueError("a prime in two IND components")
    core = [p for p in ell if p not in in_ind]
    if base is None:
        base, p0 = [], 1
        for p in sorted(core, key=lambda p: ordm[p]):
            if lcm([p0, ordm[p]]) <= 128:
                base.append(p)
                p0 = lcm([p0, ordm[p]])
    core = [p for p in core if p not in base]
    return per, base, core, indmap
