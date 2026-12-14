"""Compare rebuilt JSON with the certificate and truncate the exact binary64 sum."""

import json
import sys
from fractions import Fraction
from pathlib import Path


def compare(path, expected):
    data = json.loads(Path(path).read_text())
    if data != json.loads(Path(__file__).with_name(expected).read_text()):
        raise ValueError(f"recomputed output differs from {expected}")
    return data


def main():
    _, tails_path, r0c_path = sys.argv
    ab = compare(tails_path, "E.tails.out.json")
    c = compare(r0c_path, "r0c_E_1e8.json")
    if (c["x"], c["t1"], c["n"]) != (100_000_000, 1200, 5_760_124):
        raise ValueError("unexpected class (c) parameters or prime count")
    total = sum(map(Fraction, (ab["r0a_lo"], ab["r0b_lo"], c["r0c_lo"])))
    scale = 10**10
    lower = total * scale // 1
    if lower != 19_366_749_103 or total <= Fraction(lower, scale):
        raise ValueError(f"unexpected lower sum {total}")
    print(f"Exact lower sum = {total}")
    print(f"PASS: R0 > {lower // scale}.{lower % scale:010d}")


if __name__ == "__main__":
    main()
