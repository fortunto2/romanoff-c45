"""Verify profiles using the pinned v1.4.0 checkout."""
import os
import argparse
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
if not os.environ.get("PBK_V1"):
    raise SystemExit("Set PBK_V1 to a clean romanoff-c45 v1.4.0 checkout or use rs/replay.sh")
DEFAULT = Path(os.environ["PBK_V1"])
PIN = "4fc216bb5f85ec62a382ce26aa85c7b166eedfad"
CACHE = HERE / "cache"
NAMES = {3: "Three", 5: "Five", 6: "Six", 7: "Seven", 10: "Ten"}


def require(condition, what):
    if not condition:
        raise ValueError(what)


def output(*args):
    return subprocess.check_output(args, text=True)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def ceiling(value, places):
    scale = 10**places
    n = -(-value.numerator * scale // value.denominator)
    return f"{n // scale}.{n % scale:0{places}d}"


def table_rows(tex, header):
    require(tex.count(header) == 1, f"missing or duplicate table {header}")
    table = tex.split(header, 1)[1].split(r"\end{tabular}", 1)[0]
    body = table.split(r"\midrule", 1)[-1].split(r"\bottomrule", 1)[0]
    return [line.strip() for line in body.splitlines() if line.strip()]


def check_witness(tex, b, witness):
    headers = (
        r"\(b\)&\(q\)&Base hits \((p,j)\)& \(l\)& Survivors\\",
        r"\(b\)&\(y/2\)& Enclosure of \(\theta_b\)&\(y\)\\",
    )
    for line, header in zip(witness.splitlines(), headers, strict=True):
        rows = table_rows(tex, header)
        require(
            len(rows) == len(NAMES) and rows[list(NAMES).index(b)] == line,
            f"witness table mismatch for {line}",
        )


def parse_solves(solves):
    runs = {}
    for line in solves:
        match = re.fullmatch(
            r"b=(?P<b>\d+) m=12 orders=\[(?P<orders>\d+, \d+)\] paired=(?P<paired>true|false) "
            r"limit=(?P<limit>\d+) K=(?P<K>\d+) scalar_up=(?P<scalar_up>0\.\d{12}) "
            r"upper=(?P<upper>0\.\d{12}) ceil=(?P<ceil>0\.\d{8}) pairs=(?P<pairs>\d+)",
            line.strip(),
        )
        if match is None:
            raise ValueError(f"bad solve {line}")
        fields = match.groupdict()
        key = (int(fields["b"]), fields["paired"] == "true")
        require(key not in runs, f"duplicate solve {key}")
        upper, bound = F(fields["upper"]), fields["ceil"]
        require(upper < F(bound) and ceiling(upper, 8) == bound, f"invalid ceiling for {key}")
        runs[key] = fields
    require(set(runs) == {(b, p) for b in NAMES for p in (False, True)}, "wrong solve set")
    return runs


def check_results(repo, tex, solves):
    pbk = repo / "certs/pbk"
    manifest = json.loads((pbk / "pbk-expected.json").read_text())
    runs = parse_solves(solves)

    # K is common to both columns and printed in the rounding paragraph.
    k = runs[6, True]["K"]
    require(rf"\(K={k}\) bits for grouping" in tex, "grouping precision")
    # Scalar-control precision comes from the released units.cfg files (gate round 3 nit).
    scalar_k = {
        re.search(r"\bK=(\d+)", (pbk / f"upper/certs/b{b}/units.cfg").read_text()).group(1)
        for b in NAMES
    }
    require(len(scalar_k) == 1, f"scalar K differs across bases: {scalar_k}")
    (sk,) = scalar_k
    require(rf"(\({sk}\) in the scalar controls)" in tex, "scalar precision, rounding paragraph")
    require(rf"hash-checked \(K={sk}\) atoms" in tex, "scalar precision, Inputs")
    binary, target, _ = profile(repo)
    controls = [rf"2&65520&{ceiling(F(binary), 12)}&{target}&---&---&---\\"]
    expected = []
    for b in NAMES:
        plain, paired = runs[b, False], runs[b, True]
        require(plain["K"] == paired["K"] == k, f"K mismatch for {b}")
        require(plain["pairs"] == "0", f"unexpected scalar pairs for {b}")
        require(plain["orders"] == paired["orders"], f"orders mismatch for {b}")
        require(plain["limit"] == paired["limit"], f"limit mismatch for {b}")
        limit, remainder = divmod(int(plain["limit"]), 1_000_000)
        require(not remainder, f"nonintegral limit in millions for {b}")
        orders = plain["orders"].replace(" ", "")
        evaluation = (pbk / f"upper/certs/b{b}/eval.txt").read_text()
        control = ceiling(F(scalar_value(evaluation)), 12)
        period = 65520 if b == 6 else 720720
        published = manifest["upper"][str(b)]
        controls.append(
            rf"{b}&{period}&{control}&{published}&\({orders}\)&{limit}&{paired['pairs']}\\"
        )
        cells = [str(b), manifest["laverdi"][str(b)], published, plain["ceil"], paired["ceil"]]
        expected.append("&".join(cells) + r"\\")
    parameters = table_rows(tex, r"\(b\)&\(T_0\)&Control (12 places)&Ceiling&Orders&Limit&Pairs\\")
    require(parameters == controls, f"Controls mismatch\nexpected {controls}\ngot {parameters}")
    actual = table_rows(tex, r"\(b\)&LaVerdi&v1.4.0&Same units, \(m=12\)&Paired units\\")
    require(actual == expected, f"Results mismatch\nexpected {expected}\ngot {actual}")

    comparisons = []
    for b in (6, 7):
        row = runs[b, True]
        scalar, upper = row["scalar_up"], row["upper"]
        require(F(scalar) > F(upper), f"comparison for {b}")
        comparisons.append(f"{scalar} > {upper}")
    block = rf"""For \(b=6,7\) the runs below
retain different units from those in the witnesses. For these bases
the paired replay gives the following comparisons at the same
\(K={k}\), from \texttt{{scalar\_up}} to \texttt{{upper}}, respectively:
\[
 {comparisons[0]},\qquad
 {comparisons[1]} .
\]"""
    require(tex.count(block) == 1, "ordered scalar comparisons")
    print("Results PASS (controls, parameters, ordered comparisons, ten solver ceilings)")


def scalar_value(result):
    values = re.findall(r"^S_up40 (0\.\d{40})$", result, re.MULTILINE)
    require(len(values) == 1, "missing S_up40")
    return values[0]


def profile(repo):
    data = json.loads((repo / "certs/c45-51-profile/result.json").read_text())
    seed = "certs/c45-51/seed_histogram.txt"
    require(digest(repo / seed) == data["sha256"][seed], "C45 seed histogram hash")
    run = data["runs"]["vec_400"]
    require(data["bound_run"] == "vec_400" and run["cells"] == 1088673, "wrong run")
    value = (1 - F(run["a"])) / 2 + F(run["b"])
    require(value == F(run["S_exact_of_parts"]) == F(141020067608644857, 2**58), "C45 fraction")
    require(ceiling(value, 12) == run["S_up12"] == data["bound"], "C45 rounding")
    require("2&65520&0.489261643730&0.48926165&" in (HERE/"main.tex").read_text(), "C45 control")
    require(value < F("0.48926165") < F(data["laverdi"]), "C45 comparison")
    return ceiling(value, 40), "0.48926165", "profile parts"


def scalar(repo, exe, b, rebuild):
    pbk = repo / "certs/pbk"
    cert = pbk / f"upper/certs/b{b}"
    hashes = dict(line.split() for line in (cert / "SHA256SUMS").read_text().splitlines())
    base = (cert / "base.txt").read_text().strip()
    cfg = (cert / "units.cfg").read_text().strip()
    require(cfg == "N=1000000 K=17 PERIOD=12 GSIZE=3 DMAX=200", "unit settings")
    upb = (sys.executable, "-I", "-B", pbk / "upper/upb.py")
    with TemporaryDirectory(dir=CACHE) as tmp:
        work = Path(tmp)
        units, primes, hist = work / "units", work / "primes", work / "hist"
        output(*upb, "units", str(b), base, "1000000", units, primes, "12", "3", "200")
        require(digest(units) == hashes["units"], "units hash")
        require(digest(primes) == hashes["primes"], "primes hash")
        require(
            gzip.decompress((cert / "primes.txt.gz").read_bytes()) == primes.read_bytes(), "primes"
        )
        witness = output(exe.with_name("witness"), str(b), cert / "base.txt", primes)
        check_witness((HERE / "main.tex").read_text(), b, witness)
        atoms = CACHE / f"atoms-{b}.txt"
        if rebuild or not atoms.exists() or digest(atoms) != hashes["atoms"]:
            fresh = work / "atoms"
            with units.open("rb") as src, fresh.open("wb") as dst:
                subprocess.run(
                    [exe, "17"], stdin=src, stdout=dst, stderr=subprocess.DEVNULL, check=True
                )
            require(digest(fresh) == hashes["atoms"], "atoms hash")
            fresh.replace(atoms)
        with gzip.open(cert / "seed_histogram.txt.gz") as src, hist.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        require(digest(hist) == hashes["seed_histogram"], "histogram hash")
        result = output(*upb, "eval", str(b), base, hist, atoms, primes, "12")
    require(result == (cert / "eval.txt").read_text(), "recomputed eval.txt differs")
    s = scalar_value(result)
    manifest = json.loads((pbk / "pbk-expected.json").read_text())
    target = manifest["upper"][str(b)]
    rival = manifest["laverdi"][str(b)]
    require(f"{b}&{rival}&{target}&" in (HERE/"main.tex").read_text(), "published columns")
    require(ceiling(F(s), 8) == target and F(s) < F(target) < F(rival), "ceiling or rival")
    return s, target, "scalar + strict witness"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=DEFAULT)
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--results", action="store_true", help="check ten solve lines from stdin")
    args = parser.parse_args()
    repo = args.repo.resolve()
    git = ("git", "-C", repo)
    require(output(*git, "rev-parse", "HEAD").strip() == PIN, "wrong release")
    require(
        not output(
            *git,
            "status",
            "--porcelain",
            "--",
            "certs",
            "checks/laverdi-r8",
            "profile/profconv/src",
        ),
        "dirty release",
    )
    if args.results:
        check_results(repo, (HERE / "main.tex").read_text(), sys.stdin)
        return 0
    CACHE.mkdir(parents=True, exist_ok=True)
    print(" b  recomputed upper (ceiling at 40 digits)     paper       calculation", flush=True)
    with TemporaryDirectory(dir=CACHE) as tmp:
        exe = Path(tmp) / "romconv"
        subprocess.run(
            ["rustc", "-O", repo / "checks/laverdi-r8/romconv/src/main.rs", "-o", exe], check=True
        )

        subprocess.run(
            [
                "rustc",
                "-O",
                "-C",
                "overflow-checks=yes",
                HERE / "witness.rs",
                "-o",
                exe.with_name("witness"),
            ],
            check=True,
        )

        def row(b):
            try:
                if b == 2:
                    profconv = exe.with_name("profconv")
                    output(
                        "rustc",
                        "--edition=2021",
                        "-O",
                        repo / "profile/profconv/src/main.rs",
                        "-o",
                        profconv,
                    )
                    output(profconv, "check")
                    s, target, kind = profile(repo)
                else:
                    s, target, kind = scalar(repo, exe, b, args.rebuild)
                period = 65520 if b in (2, 6) else 720720
                row_start = f"{b}&{period}&{ceiling(F(s), 12)}&{target}&"
                require(row_start in (HERE / "main.tex").read_text(), "H1 table")
                print(f"{b:2}  {s}  {target}  {kind}  PASS", flush=True)
                return True
            except (
                OSError,
                ValueError,
                KeyError,
                ArithmeticError,
                subprocess.SubprocessError,
            ) as exc:
                print(f"{b:2}  FAIL  {exc}", flush=True)
                return False

        first = row(2)
        with ThreadPoolExecutor(max_workers=2) as pool:
            rest = list(pool.map(row, NAMES))
        return int(not (first and all(rest)))


if __name__ == "__main__":
    sys.exit(main())
