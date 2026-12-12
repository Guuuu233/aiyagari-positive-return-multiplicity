# Verifier changes, v1 → v2 (T18 Gate 1 revision)

Reason: Gate 1 review by GPT-6.2 (gate1/GATE1_REVIEW_GPT62_20261212.md), items M2 and minor 5.

## Programs and hashes

| File | v1 SHA-256 | v2 SHA-256 |
|---|---|---|
| verify_cert.py | 62e83cbd56176d203d1c92030c4f7b395035ef9bc709b339a20031e73d2447c8 | fd0afa26d46c2c5a930df961bc3b2253855fa64bf49d93a8d4dc9f029aa2f9e2 |
| test_mutations.py | 54d3bb15a47bfec925fe98c7d71381026ec7219f25a40d9caa0e83dc6fb21d78 | f6e9f717a749daf12525a209dde4d0f3ad7c4d65cb466e16d3dac459100697d3 |

v1 copies: programs/verify_cert_v1.py, programs/test_mutations_v1.py. v2: code/t18_verify/. Full unified diff: verifier_v1_v2.diff (this folder).

## What changed

1. chain_mean(): before the propagation loop, an exact-integer check 2^56 + 4·Na·steps < floor(2^63/100); otherwise reject. The in-loop check is kept as a redundant check. (M2)
2. verify(): kind must be `interval` or `point`; a point certificate needs Ra = Rb; Hs and HA must be positive powers of two; n ≥ 2 and Na ≥ 2 (integers); 0 ≤ k0 < n−1 checked before the old "k0 misplaced" test. (minor 5)
3. New `--prove CERTDIR`: loads MANIFEST.json; the *.t18c files on disk must equal the manifest list exactly (no duplicates); each file's size and SHA-256 must match; verifies all certificates; checks kind, regime, claimed sign and exact endpoints against the manifest; combines only the results of this run into the theorem; exits 1 on failure. (minor 5)
4. `--theorem LOG` kept as a log summary only; its output now says "NOT a verification". (minor 5)
5. test_mutations.py: five new mutations (h_zero, x0_above_e0, interval_as_point, chain_steps_overflow, ha_zero); 13 in total.

No change to any numerical test, tolerance, rounding direction or model constant. Certificates unchanged: input SHA-256s identical to verify_v1/inputs_sha256.txt.

## Full rerun (this folder)

- Command: run.sh (`env -i PATH=/usr/bin:/bin python3 -I verify_cert.py --prove in --jobs 4 --out results.jsonl`), started 2026-12-12T12:53:48Z; CPython 3.13.18, numpy 2.5.3, Linux x86_64, 4 cores (env.txt).
- Result: exit 0; 36/36 certificates ok; 40,645,528 nodes; wall time 10 min 13 s (time_prove.txt).
- Theorem (theorem.json), from this run only: analytic bound 0.7156; negative sign covers [0.703125, 1.0009765625]; point signs (−, +, −, +) at 1.0009765625, 1.109375, 1.5, 2.25; theorem_verified_in_this_run = true.
- Every per-certificate field (n, abar, node counts, A_upper, A_lower, D, margin, steps, Na, verified sign) is identical to verify_v1/results.jsonl for all 36 certificates; only timing fields differ.
- Mutations (mutations.log): all 13 rejected, each for the intended reason. ALL_MUTATIONS_REJECTED.
- Overflow bound on this certificate set: max Na = 72,303, max steps = 1,350, 2^56 + 4·72,303·1,350 = 72,057,594,428,364,136 < 92,233,720,368,547,758.
