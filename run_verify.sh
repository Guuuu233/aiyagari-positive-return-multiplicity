#!/bin/bash
# One-command verification of the 36 existing certificates.
# Usage:  bash run_verify.sh [JOBS] [OUTDIR]
#   JOBS   parallel worker processes (default 4)
#   OUTDIR where logs go (default logs/rerun_<UTC timestamp>). A relative OUTDIR is taken
#          relative to the package root; an absolute one is used as given. OUTDIR must not
#          exist or must be empty, so that one folder never mixes two runs.
# Needs only python3 (>= 3.10) and numpy.  Runs with an empty environment and python -I.
set -u
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"
JOBS="${1:-4}"
OUT="${2:-logs/rerun_$(date -u +%Y%m%dT%H%M%SZ)}"
case "$OUT" in /*) ;; *) OUT="$ROOT/$OUT" ;; esac
if [ -e "$OUT" ] && [ -n "$(ls -A "$OUT" 2>/dev/null)" ]; then
  echo "refusing to write into $OUT: it exists and is not empty (choose a new OUTDIR)" >&2; exit 2
fi
mkdir -p "$OUT" || { echo "cannot create $OUT" >&2; exit 2; }
PY="$(command -v python3)"
{ echo "date_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)"; uname -srm; "$PY" --version;
  "$PY" -c 'import numpy,platform;print("numpy",numpy.__version__);print(platform.platform())'; nproc; } > "$OUT/env.txt" 2>&1
( cd certificates && sha256sum MANIFEST.json *.t18c ) > "$OUT/inputs_sha256.txt"
( cd verify && sha256sum verify_cert.py test_mutations.py ) > "$OUT/verifier_sha256.txt"
echo "verifying 36 certificates with $JOBS jobs; this takes about 10 minutes on 4 cores ..."
( cd verify && time env -i PATH=/usr/bin:/bin "$PY" -I verify_cert.py --prove ../certificates --jobs "$JOBS" --out "$OUT/results.jsonl" > "$OUT/stdout.txt" 2> "$OUT/run.log" ) 2> "$OUT/time_prove.txt"
RC=$?
echo "prove exit: $RC" >> "$OUT/time_prove.txt"
echo "running the 13 tamper tests ..."
( cd verify && time env -i PATH=/usr/bin:/bin "$PY" -I test_mutations.py ../certificates/cert_0.7031250000_0.7265625000.t18c ../certificates/cert_0.8750000000_0.9062500000.t18c > "$OUT/mutations.log" 2>&1 ) 2> "$OUT/time_mut.txt"
if grep -q '^ALL_MUTATIONS_REJECTED' "$OUT/mutations.log"; then MRC=0; else MRC=1; fi
echo "mutations all rejected: $([ $MRC -eq 0 ] && echo yes || echo NO)" >> "$OUT/time_mut.txt"
grep '^# THEOREM' "$OUT/results.jsonl" | tail -1
if [ $RC -eq 0 ] && [ $MRC -eq 0 ]; then echo "RESULT: PASS (logs in $OUT)"; exit 0; else echo "RESULT: FAIL (prove $RC, mutations $MRC; logs in $OUT)"; exit 1; fi
