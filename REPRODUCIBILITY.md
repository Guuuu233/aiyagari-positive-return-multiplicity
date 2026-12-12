# Reproducibility statement

## What was run
| Run | Folder | Who | Result |
|---|---|---|---|
| Reference run, verifier v2 | logs/verify_v2/ | executing AI agent (Claude) | 36/36 certificates, theorem verified in the run; 13/13 tamper tests rejected |
| Earlier verifier v1 | logs/verify_v1_history/ | executing AI agent | identical values for every certificate |
| Clean re-verification from a fresh copy and a fresh Python environment | logs/clean_rerun_20261212/ | executing AI agent | 36/36, theorem verified, 13/13 rejected, RESULT: PASS |
| Full run of the current run_verify.sh, called from outside the repository | logs/final_script_check_20261212/ | executing AI agent | 36/36, theorem verified, 13/13 rejected, RESULT: PASS; every per-certificate field except timings identical to verify_v2 |

All runs used CPython 3.13.18 and NumPy 2.5.3 on Linux x86_64 with 4 cores (VERSIONS.txt).

## What this does and does not establish
- These runs are an **internal computational reproduction**: the same AI agent, on the same type of
  cloud machine, verified the certificates more than once.
- The Gate 2 cross-model reviewer (ChatGPT) checked file hashes, compared the result logs and
  regenerated Tables 1-2 from them, but **did not** rerun the verifier on the certificates or the
  tamper tests.
- **No independent third-party reproduction** has been made yet. Reports of independent runs of
  `bash run_verify.sh` (with platform, Python and NumPy versions and the `# THEOREM` line) are welcome
  through the repository's issue tracker.
- The certificates were verified, not regenerated, in the runs above. Regenerating them uses
  floating-point arithmetic and may give files that differ byte for byte; such files are acceptable if
  they pass the exact verifier.
- The verifier assumes the correctness of the Python interpreter and of NumPy integer arithmetic
  (paper, Appendix E).
