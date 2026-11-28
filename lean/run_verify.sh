#!/usr/bin/env bash
# Build the formal companion, print the axioms of every theorem in the ten Alien Hodge modules, and replay the
# environment in the kernel. Low priority, five threads (the M5 window shares the machine).
# Usage: bash run_verify.sh   (from this directory); logs in ../out/verify/.
set -u
cd "$(dirname "$0")"
LAKE="$HOME/.elan/bin/lake.exe"
OUT=../out/verify
mkdir -p "$OUT"
export LEAN_NUM_THREADS=5
echo "start $(date -Iseconds)" > "$OUT/status.log"
nice -n 15 "$LAKE" build AlienHodgeMotives > "$OUT/build.log" 2>&1
echo "build exit $? $(date -Iseconds)" >> "$OUT/status.log"
nice -n 15 "$LAKE" env lean PrintAxioms.lean > "$OUT/axioms.log" 2>&1
echo "axioms exit $? $(date -Iseconds)" >> "$OUT/status.log"
nice -n 15 "$LAKE" env leanchecker --fresh AlienHodgeMotives > "$OUT/replay.log" 2>&1
echo "replay exit $? $(date -Iseconds)" >> "$OUT/status.log"
