#!/usr/bin/env bash
# Rebuild romphase from superdupercomputer v0.1.3 and check C45 < 0.4892527 on ../c45-51-profile.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
data="$here/../c45-51-profile"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
git clone -q --depth 1 --branch v0.1.3 https://github.com/fortunto2/superdupercomputer "$work/sdc"
cd "$work/sdc"
test "$(git rev-parse HEAD)" = cd46227d7968d09c93dc58fa063b386292108086
ROMANOFF_C45_PROFILE="$data" cargo test --locked --release -p romanoff --test phase
cargo run -q --locked --release -p romanoff --bin romphase -- --data "$data" --grid 131072 | tee "$work/out.txt"
expected='C45 upper bound = 57811966916019030028260781686030578237747017040031120541891/118163829334541077700024139005157455304052247541114191478784 (<= 0.489252652369143526)'
if grep -Fxq "$expected" "$work/out.txt" && tail -n 1 "$work/out.txt" | grep -Fxq PASS; then echo "verify: PASS"; else echo "verify: FAIL"; exit 1; fi
