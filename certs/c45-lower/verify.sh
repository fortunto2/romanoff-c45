#!/usr/bin/env bash
# Verify the L_4S lower bound for Romanoff's constant.
#   ./verify.sh            evaluate the published cells (numpy, 70-90 CPU-min)
#   ./verify.sh --r0       check the prime table and recompute the lower endpoint of R0 (python-flint)
#   ./verify.sh --checks   compare small moduli and check the tail delta (numpy and mpmath)
#   ./verify.sh --rebuild  rebuild cells from run.json (~10 min on 12 threads), then evaluate
set -euo pipefail
cd "$(dirname "$0")"
PROCS=${PROCS:-4}
build() (
  cd engine
  target=${CARGO_TARGET_DIR:-target}
  cargo build --release --locked -q -j2 --target-dir "$target" || exit 1
  cd "$target/release" || exit 1
  echo "$PWD/romlow"
)
check_inputs() {
  python3 -I -c '
import json
from fractions import Fraction
run, bg = (json.load(open(p)) for p in ("run.json", "bg.json"))
if run["bg"] != bg["bg"]:
    raise SystemExit("run.json and bg.json disagree on weights")
parts = [Fraction(bg["r0up"][k+"_up"]) for k in ("beta", "gamma", "delta", "stop")]
if min(parts) < 0 or Fraction(run["theta"]) < sum(parts):
    raise SystemExit("invalid tail parts or theta below their exact sum")
'
}
evaluate() {
  # The evaluator writes diagnostics followed by one JSON record.
  python3 -I check_l4s.py --run "$1" --cells "$2" --procs "$3" | tee "$tmp/eval.log"
  tail -n 1 "$tmp/eval.log" | python3 -I -c '
import json, math, sys
from fractions import Fraction
ev = json.load(sys.stdin)
d, engine = ev["d_lower"], json.load(open(sys.argv[1]))["d"]
if not all(map(math.isfinite, (engine, d, ev["e_a"], ev["sample_min_rel_slack"]))):
    raise SystemExit("nonfinite evaluator or engine result")
if sys.argv[2] == "production":
    if Fraction(min(d, engine)) < Fraction("0.11140885"):
        raise SystemExit("production result below 0.11140885")
elif not 0 <= d - engine <= 1e-12:
    raise SystemExit("small-case evaluator must be within 1e-12 above engine")
' "$4" "$5"
}
rebuild() {
  python3 -I -c '
import json, sys
run = json.load(open(sys.argv[1]))
run["dump"] = sys.argv[2]
json.dump(run, sys.stdout)
' "$1" "$tmp/cells" > "$tmp/run.json"
  "$R" l4s-run "$tmp/run.json" | tee "$tmp/engine.json"
  evaluate "$tmp/run.json" "$tmp/cells" "$2" "$tmp/engine.json" "$3"
}
tmp=$(mktemp -d)
trap 'rm -f "$tmp"/{tails.json,r0c.json,cells.bin,cells.json,run.json,engine.json,eval.log} && rmdir "$tmp"' EXIT
case "${1:-}" in
  --r0)
    R=$(build)
    cd r0
    python3 -I check_primes.py
    "$R" tails E.tails.in.json "$tmp/tails.json"
    "$R" r0c E.tails.in.json 100000000 1200 > "$tmp/r0c.json"
    python3 -I check_sum.py "$tmp/tails.json" "$tmp/r0c.json" ;;
  --checks)
    check_inputs
    R=$(build)
    for c in tiny small medium; do
      echo "== $c"
      "$R" l4s-check "checks/$c.json" | python3 -I -c '
import json, math, sys
r = json.load(sys.stdin)
print(r)
if not all(map(math.isfinite, r.values())):
    raise SystemExit("nonfinite brute-force comparison")
if not (0 <= r["fold_worst"] <= 1 and -1e-12 <= r["diff"] == r["engine"] - r["brute"] <= 0):
    raise SystemExit("fold ratio exceeds one or engine is not within 1e-12 below brute force")
'
    done
    python3 -I check_delta.py
    for c in tiny tiny_merged; do rebuild "checks/$c.json" 2 small; done ;;
  --rebuild)
    check_inputs
    R=$(build)
    rebuild run.json "$PROCS" production ;;
  "")
    check_inputs
    [ -f final.bin ] || { echo "download final.bin.gz from the release and gunzip it here"; exit 1; }
    shasum -a 256 -c SHA256SUMS
    evaluate run.json final "$PROCS" engine.json production ;;
  *) echo "unknown option: $1" >&2; exit 2 ;;
esac
