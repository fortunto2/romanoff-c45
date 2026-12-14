"""Check the note's decimal claims against every stored certificate, then rebuild the lower runs."""

import json
import math
import re
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

BASES = ("3", "5", "6", "7", "10")
RUNS = (*BASES, "3p", "10p")
EXPECTED = json.loads(Path("pbk-expected.json").read_text())


def decimal(s, places):
    if not isinstance(s, str) or not re.fullmatch(rf"[0-9]\.[0-9]{{{places}}}", s):
        raise ValueError(f"Invalid {places}-place decimal {s!r}")
    return F(s)


def stored():
    for section, keys in (("lower", RUNS), ("upper", BASES), ("r0", ("2", *BASES))):
        if set(EXPECTED[section]) != set(keys):
            raise SystemExit(f"Incorrect {section} manifest keys")
    totals = {}
    for b, ceiling in EXPECTED["r0"].items():
        data = json.loads(Path(f"lower/r0/r0b{b}.json").read_text())
        totals[b] = F(data["total_up"])  # exact binary64, like the lower driver
        if not 0 < totals[b] < decimal(ceiling, 6):
            raise SystemExit(f"b={b}: expected 0 < R0 total_up < {ceiling}")
    for b, ceiling in EXPECTED["upper"].items():
        lines = Path(f"upper/certs/b{b}/eval.txt").read_text().splitlines()
        if lines[0].split()[0] != f"b={b}" or not lines[1].startswith("S_up40 "):
            raise SystemExit(f"b={b}: invalid upper evaluation")
        if not 0 < decimal(lines[1][7:], 40) < decimal(ceiling, 8):
            raise SystemExit(f"b={b}: expected 0 < S_up40 < {ceiling}")
    runs = {}
    for tag in RUNS:
        b = tag.removesuffix("p")
        spec = EXPECTED["lower"][tag]
        run = runs[tag] = json.loads(Path(f"lower/runs/b{tag}.json").read_text())
        if (run["b"], math.prod(run["ell"]), run["per"], run["lmax"]) != (
            int(b),
            spec["modulus"],
            spec["period"],
            300000,
        ):
            raise SystemExit(f"b={tag}: lower run parameters differ")
        if F(run["r0up"]) != totals[b]:
            raise SystemExit(f"b={tag}: r0up differs from stored R0")
        if F(run["bound_exact"]) < decimal(spec["decimal"], 7 if tag.endswith("p") else 8):
            raise SystemExit(f"b={tag}: bound_exact below {spec['decimal']}")
    return runs


def rebuild(tmp):
    for tag, run in stored().items():
        out = tmp / f"b{tag}.json"
        with out.with_suffix(".log").open("w") as log:
            subprocess.run(
                [
                    sys.executable,
                    "lower/lowb.py",
                    "--b",
                    str(run["b"]),
                    "--ell",
                    ",".join(map(str, run["ell"])),
                    "--r0up",
                    run["r0up"],
                    "--lmax",
                    "300000",
                    "--work-dir",
                    str(tmp / tag),
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=log,
            )
        actual = json.loads(out.read_text())
        for key in sorted((actual.keys() | run.keys()) - {"seconds", "primes"}):
            if key not in actual or key not in run or actual[key] != run[key]:
                raise SystemExit(f"b={tag}: rebuilt {key} differs")
        v = F(actual["bound_exact"])
        print(
            f"b={tag}: d >= 0.{v.numerator * 10**10 // v.denominator:010d} (rounded down, exact match)",
            flush=True,
        )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        stored()
        print("7 lower, 5 upper and 6 R0 certificates imply all published decimals")
    else:
        rebuild(Path(sys.argv[1]).resolve())
