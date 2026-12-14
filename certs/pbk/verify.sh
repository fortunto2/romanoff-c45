#!/bin/bash
# --r0 adds the six R0 rebuilds. --full also regenerates all five production histograms.
set -euo pipefail
if [[ ${PYTHONOPTIMIZE+x} ]]; then
  echo "Refusing to verify with PYTHONOPTIMIZE set" >&2
  exit 2
fi
if (( $# > 1 )) || { (( $# == 1 )) && [[ $1 != --full && $1 != --r0 ]]; }; then
  echo "Usage: ./verify.sh [--r0|--full]" >&2
  exit 2
fi
mode=${1:-}
selection=${UPPER_BASES-"3 5 6 7 10"}
[[ $selection =~ ^[0-9\ ]+$ ]] || { echo "Invalid UPPER_BASES" >&2; exit 2; }
read -r -a bases <<< "$selection"
checked=""
for b in "${bases[@]}"; do
  case "$b" in
    3|5|6|7|10) ;;
    *) echo "Unknown upper base $b" >&2; exit 2 ;;
  esac
  [[ " $checked " != *" $b "* ]] || { echo "Duplicate upper base $b" >&2; exit 2; }
  checked="${checked:+$checked }$b"
done
[[ -n $checked ]] || { echo "No upper bases" >&2; exit 2; }
if [[ $mode == --full ]] && (( ${#bases[@]} != 5 )); then
  echo "--full requires all five upper bases. Unset UPPER_BASES." >&2
  exit 2
fi

cd "$(dirname "$0")"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
export PYTHONDONTWRITEBYTECODE=1
export ROMLOW="$PWD/lower/engine/target/release/romlow"
echo "== hashes"
shasum -a 256 -c SHA256SUMS --quiet
echo "SHA256SUMS ok"
echo "== decompressed histogram hashes"
for b in 3 5 6 7 10; do
  C=upper/certs/b$b
  expected=$(awk -v key="b$b" '$1 == key {print $2}' README.md)
  recorded=$(awk '$1 == "seed_histogram" {print $2}' "$C/SHA256SUMS")
  actual=$(gunzip -c "$C/seed_histogram.txt.gz" | shasum -a 256 | cut -d' ' -f1)
  [[ $actual == "$expected" && $actual == "$recorded" ]] || { echo "b=$b: histogram hash differs" >&2; exit 1; }
  echo "b=$b: $actual"
done
echo "== published decimals"
python3 pbk-check.py

echo "== engine"
( cd lower/engine && cargo build --release -q --locked --target-dir target )
"$ROMLOW" check
echo "== lower bounds (exact fractions)"
python3 pbk-check.py "$T"

echo "== R0(b) analytic tail, rational enclosures"
python3 lower/check_delta_rational.py lower/r0/r0b{2,3,5,6,7,10}.json
echo "== R0(b) secondary interval control"
python3 lower/check_delta.py lower/r0/r0b{2,3,5,6,7,10}.json | tail -1
echo "== replay of Planitzer 2015, Table 5.1 (comparison only)"
python3 lower/planitzer_replay.py --expected pbk-expected.json
echo "== base histogram moments (independent of the DP)"
python3 upper/check_moments.py upper/certs/b{3,5,6,7,10}
python3 upper/check_dp_args.py upper/certs/b{3,5,6,7,10}

echo "== histogram and upper-bound known answers"
g++ -O2 -std=c++17 -pthread -o "$T/dp_seed2" ../../dp_seed2.cpp
"$T/dp_seed2" --self-test
( cd ../../checks/laverdi-r8/romconv && cargo build --release -q --locked --target-dir target )
ROMCONV=../../checks/laverdi-r8/romconv/target/release/romconv
PATH="$PWD/${ROMCONV%/*}:$PATH" python3 upper/test_upb.py "$T/dp_seed2"
echo "== upper bounds"
for b in "${bases[@]}"; do
  C=upper/certs/b$b
  BASE=$(cat "$C/base.txt")
  # Pin all five numeric settings, including the allocation exponent K.
  cfg=$(cat "$C/units.cfg")
  [[ $cfg == "N=1000000 K=17 PERIOD=12 GSIZE=3 DMAX=200" ]] || { echo "b=$b: invalid units.cfg"; exit 1; }
  read -r N K PERIOD GSIZE DMAX <<< "$cfg"
  N=${N#N=} K=${K#K=} PERIOD=${PERIOD#PERIOD=} GSIZE=${GSIZE#GSIZE=} DMAX=${DMAX#DMAX=}
  gunzip -c "$C/seed_histogram.txt.gz" > "$T/hist.txt"
  python3 -I -B upper/upb.py units "$b" "$BASE" "$N" "$T/units.txt" "$T/primes.txt" "$PERIOD" "$GSIZE" "$DMAX"
  "$ROMCONV" "$K" < "$T/units.txt" > "$T/atoms.txt" 2> "$T/romconv.log"
  python3 -I -B upper/upb.py eval "$b" "$BASE" "$T/hist.txt" "$T/atoms.txt" "$T/primes.txt" "$PERIOD" > "$T/eval.txt"
  gunzip -c "$C/primes.txt.gz" | cmp - "$T/primes.txt"
  for x in "units units" "atoms atoms" "primes primes"; do
    read -r label file <<< "$x"
    expected=$(grep "^$label " "$C/SHA256SUMS" | cut -d' ' -f2)
    actual=$(shasum -a 256 < "$T/$file.txt" | cut -d' ' -f1)
    [[ $expected == "$actual" ]] || { echo "b=$b: $label hash differs"; exit 1; }
  done
  diff "$C/eval.txt" "$T/eval.txt"
  echo "b=$b: $(grep S_up "$C/eval.txt") (rebuilt, identical)"
  if [[ $mode == --full ]]; then
    read -r -a args < "$C/dp_args.txt"
    "$T/dp_seed2" "${args[@]}" > "$T/hist2.txt"
    cmp "$T/hist2.txt" "$T/hist.txt"
    echo "  base histogram rebuilt byte for byte"
  fi
done

if [[ $mode == --r0 || $mode == --full ]]; then
  echo "== R0(b) upper bounds"
  for b in 2 3 5 6 7 10; do
    "$ROMLOW" r0up - 30000000 300 3000000 2 "$b" > "$T/r0.json"
    python3 - "$T/r0.json" "lower/r0/r0b$b.json" <<'PY'
import json, sys
from pathlib import Path
a, b = (json.loads(Path(p).read_text()) for p in sys.argv[1:])
if a != b:
    keys = sorted(k for k in a.keys() | b.keys() if k not in a or k not in b or a[k] != b[k])
    raise SystemExit(f"{sys.argv[2]}: rebuilt fields differ: {keys}")
print(sys.argv[2], "all fields match")
PY
  done
fi
if (( ${#bases[@]} == 5 )); then
  echo "ALL CHECKS PASSED"
else
  echo "PARTIAL: upper bases checked: $checked"
fi
