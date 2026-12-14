#!/bin/bash
# Package an upper-bound certificate for base B from a finished dp_seed2 histogram.
# usage: [MODE=hier|groups] cert.sh B PICKDIR HIST OUTDIR [N=1000000] [K=17] [GSIZE=3] [DMAX=200]
#   PICKDIR holds pick.txt (line 1: dp_seed2 --groups/--hier args, line 2: base list)
# Writes OUTDIR/{base.txt, dp_args.txt, seed_histogram.txt.gz, units.cfg, primes.txt.gz, eval.txt, SHA256SUMS}.
# The bound is S in eval.txt (rounded up at 40 digits); rerun = the same commands with the same inputs.
set -euo pipefail
B=$1 PD=$2 HIST=$3 O=$4 N=${5:-1000000} K=${6:-17} G=${7:-3} DM=${8:-200}
HERE=$(cd "$(dirname "$0")" && pwd)
ROMCONV=${ROMCONV:-romconv}
mkdir -p "$O"
BASE=$(sed -n 2p "$PD/pick.txt")
echo "$BASE" > "$O/base.txt"
if [ "${MODE:-hier}" = hier ]; then
  echo "--base $B --fuse 2 --sigma-limit 16000000 --hier $(sed -n 1p "$PD/pick.txt")" > "$O/dp_args.txt"
else
  echo "--base $B --groups 12 $(sed -n 1p "$PD/pick.txt" | tr '|' '/')" > "$O/dp_args.txt"
fi
echo "N=$N K=$K PERIOD=12 GSIZE=$G DMAX=$DM" > "$O/units.cfg"
T=$(mktemp -d)
python3 -I "$HERE/upb.py" units "$B" "$BASE" "$N" "$T/units.txt" "$T/primes.txt" 12 "$G" "$DM"
"$ROMCONV" "$K" < "$T/units.txt" > "$T/atoms.txt" 2> /dev/null
python3 -I "$HERE/upb.py" eval "$B" "$BASE" "$HIST" "$T/atoms.txt" "$T/primes.txt" 12 > "$O/eval.txt"
{
  echo "seed_histogram $(shasum -a 256 < "$HIST" | cut -d' ' -f1)"
  echo "units $(shasum -a 256 < "$T/units.txt" | cut -d' ' -f1)"
  echo "atoms $(shasum -a 256 < "$T/atoms.txt" | cut -d' ' -f1)"
  echo "primes $(shasum -a 256 < "$T/primes.txt" | cut -d' ' -f1)"
} > "$O/SHA256SUMS"
gzip -n -c "$HIST" > "$O/seed_histogram.txt.gz"
gzip -n -c "$T/primes.txt" > "$O/primes.txt.gz"
rm -rf "$T"
cat "$O/eval.txt"
