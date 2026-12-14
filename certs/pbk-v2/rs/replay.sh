#!/usr/bin/env bash
set -euo pipefail
PBK_V1=$(cd "${1:?pass the v1.4.0 checkout}" && pwd -P)
export PBK_V1
cd "$(dirname "$0")/.."
task=.
export CARGO_TARGET_DIR="$PWD/cache/target" RUSTC_WRAPPER="" RAYON_NUM_THREADS=2
mkdir -p cache
shasum -a 256 -c SHA256SUMS
python3 -B check.py
rustc --test -O -C overflow-checks=yes witness.rs -o cache/test-witness
cache/test-witness
cargo fetch --locked --manifest-path rs/Cargo.toml
flags=(--release --locked --offline -j2 --manifest-path "$task/rs/Cargo.toml")
cargo test "${flags[@]}"
cargo build "${flags[@]}"
bin=$CARGO_TARGET_DIR/release/h1
"$bin" controls
solves=()
run_case() {
    local expected=$1 result
    shift
    result=$(/usr/bin/time -p "$bin" solve "$@")
    echo "$result"
    [[ "$result" == *"upper=$expected "* ]] || { echo "expected $expected" >&2; exit 1; }
    solves+=("$result")
}
run_case 0.262221820460 6 2000000 40,60 14
run_case 0.333188025234 3 3000000 8,42 14
run_case 0.372491518060 5 3000000 8,42 14
run_case 0.284607459669 7 3000000 24,40 14
run_case 0.256804533592 10 3000000 8,21 14
run_case 0.262220664927 6 2000000 40,60 14 paired
run_case 0.333187995270 3 3000000 8,42 14 paired
run_case 0.372490695114 5 3000000 8,42 14 paired
run_case 0.284607275796 7 3000000 24,40 14 paired
run_case 0.256804392222 10 3000000 8,21 14 paired
# Always compare complete Results rows, even when all K=17 atoms were cached.
printf '%s\n' "${solves[@]}" | python3 -B "$task/check.py" --results
echo "H1 replay passed"
