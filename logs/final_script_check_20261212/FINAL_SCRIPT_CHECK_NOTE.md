# Check of the modified run_verify.sh (package 2, 2026-12-12)

Why: Gate 2 asked for packaging fixes P2 and P3 in run_verify.sh and said that if the one-command
script changed, its final way of running must be checked. The verifier and the certificates did not
change.

What was run:
- A copy of package 2 was placed in a new directory. From a different working directory (/tmp), the
  script was called as `bash <package>/run_verify.sh 4 logs/final_script_check_20261212`, a relative
  OUTDIR, which is the case P2 was about. The logs landed in <package>/logs/final_script_check_20261212,
  as intended, not in the calling directory.
- Before that, P3 was tested: with an absolute OUTDIR that held one file, and with a relative OUTDIR
  inside the package that held one file, the script printed a refusal and exited with code 2 without
  running anything.

Result (console.txt, results.jsonl, time_*.txt):
- 36/36 certificates passed; the theorem line reads theorem_verified_in_this_run: true;
  prove exit 0, wall time 10 m 28 s on 4 cores.
- 13/13 tamper tests rejected (ALL_MUTATIONS_REJECTED), 3 m 59 s.
- RESULT: PASS.
- Every per-certificate field except timings is identical to logs/verify_v2/results.jsonl.
- inputs_sha256.txt and verifier_sha256.txt are identical to those of logs/clean_rerun_20261212.
- Python environment: the session's CPython 3.13 with NumPy 2.5.3 (env.txt), run by the script
  with an empty environment and `python3 -I`.

This is the authors' own (internal) run, not an independent reproduction.
