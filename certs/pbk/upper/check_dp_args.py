"""Validate the DP inputs of the upper certificates (dp_args.txt) against the input contract of the histogram programs.

Each prime must appear once, be coprime to b(b-1) and occur in base.txt. In dp_seed2.cpp the B groups
precede '|' and the A groups follow it. A lone B group would be paired with itself.

usage: python3 check_dp_args.py certs/b3 certs/b5 ...
"""

import re
import sys
from pathlib import Path

from sympy import isprime


def check(cert: Path) -> None:
    b = int(cert.name.lstrip("b"))
    line = (cert / "dp_args.txt").read_text().removesuffix("\n")
    args = re.split(r"[ \t]+", line.strip(" \t"))
    if (
        len(args) < 8
        or args[:5] != ["--base", str(b), "--fuse", "2", "--sigma-limit"]
        or not re.fullmatch(r"[1-9][0-9]*", args[5])
        or int(args[5]) >= 2**64
        or args[6] != "--hier"
        or any(x not in ("/", "|") and not re.fullmatch(r"[1-9][0-9]*", x) for x in args[7:])
    ):
        raise SystemExit(f"{cert}: unexpected dp_args form")
    spec = " ".join(args[7:])
    if spec.count("|") != 1:
        raise SystemExit(f"{cert}: hier spec needs exactly one '|'")
    b_side, a_side = spec.split("|")
    groups_a = [g.split() for g in a_side.split("/")]
    groups_b = [g.split() for g in b_side.split("/")]
    if len(groups_b) < 2 or any(not g for g in groups_a + groups_b):
        raise SystemExit(f"{cert}: needs >= 2 B groups, >= 1 A group and no empty groups")
    primes = [int(x) for g in groups_a + groups_b for x in g]
    if len(set(primes)) != len(primes):
        raise SystemExit(f"{cert}: repeated prime")
    if not all(isprime(q) and b * (b - 1) % q for q in primes):
        raise SystemExit(f"{cert}: a prime is not prime or divides b(b-1)")
    base = [int(x) for x in (cert / "base.txt").read_text().strip().split(",")]
    if sorted(base) != sorted(primes):
        raise SystemExit(f"{cert}: dp_args primes differ from base.txt")
    print(f"b={b}: {len(primes)} distinct primes coprime to b(b-1), {len(groups_a)} A groups, {len(groups_b)} B groups, "
          f"equal to base.txt")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    for d in sys.argv[1:]:
        check(Path(d))
