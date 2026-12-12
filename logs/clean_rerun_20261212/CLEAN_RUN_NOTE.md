# Clean re-verification, 2026-12-12 (executor's own run)

- Source: deterministic tar of this package taken before the run,
  t18_repro_pre_clean.tar, SHA-256 8b0b0da4b9bfdedc19b46a902a4f8d1f007bffc6bc0fdab5a843d4a847ba1c0e.
- Extracted to a new directory; `sha256sum -c SHA256SUMS.txt` passed for all 84 files before the run.
- Fresh Python virtual environment containing only pip and numpy 2.5.3 (CPython 3.13.18, 4 cores).
  The numba and matplotlib used for generation and the figure were not installed.
- Command, from the package's verify/ directory with an empty environment:
  `env -i HOME=<new dir> PATH=<venv>/bin:/usr/bin:/bin bash run_verify.sh 4 logs/clean_rerun_20261212`
- Result: 36/36 certificates verified, theorem line `theorem_verified_in_this_run: true`,
  13 of 13 tamper tests rejected, console ends with "RESULT: PASS".
- Wall time about 15 minutes (prove about 11.5 min, tamper tests about 4 min).
- Limits: same machine type and the same executor (Claude) as the original run; this is not an
  independent computational reproduction. The certificates were verified, not regenerated.
