# Regenerating the certificates from scratch

The 36 certificates in ../certificates were produced by the programs in this folder. Checking a
certificate does not need these programs (see ../README.md, "Verify"). Use this only to rebuild them.

## Requirements
Python >= 3.10 and NumPy (reference: CPython 3.13.18, NumPy 2.5.3). No other packages.
Run time: each certificate takes about 2 to 10 minutes on one core; all 36 take about 3 hours on one
core, or under 1 hour as 4 parallel processes. Working files: about 1 GB in generate/work/
(override with the environment variable T18_WORK_DIR).

## Steps (run inside generate/)
1. Interval certificates (32, covering [0.703125, 1+2^-10] without gaps):
       python3 t18_cert_iv.py spec_final_intervals.json certiv_intervals_out.json
   The spec lists the 32 final subintervals and their regime (trunc or kappa). In the original run
   coarser intervals were tried first and bisected at exact midpoints when the sign could not be
   certified (program run_list, max depth 4); the final 32 are the ones that succeeded. Starting from
   the final list reproduces the same certificates without the failed attempts. To split the work,
   cut the spec into several JSON files and run one process per file.
2. Point certificates (R0, R1, R2, R3):
       python3 t18_cert_iv.py certiv_points_v1.json certiv_points_regen_out.json
3. Coverage check (exact rational comparison of endpoints):
       python3 t18_cert_iv_coverage.py 0.703125 1.0009765625 'certiv_intervals_out.json'
4. Export to the slim .t18c format read by the verifier:
       python3 export_slim.py ../certificates_regenerated
   export_slim.py reads coverage_final_v1.json and certiv_points_v1_out.json (the original run's
   lists) and the .npz files in the work folder.
5. Verify the regenerated set exactly as in ../README.md, pointing --prove at the new folder.
   Regenerated certificates need not be byte-identical to the shipped ones: generation uses
   floating-point arithmetic, so another platform, NumPy version or floating-point environment can
   give different bytes. A regenerated set is acceptable if it passes the exact verifier.

## Path change against the original programs
The original programs wrote to a fixed project folder. The copies here use T18_WORK_DIR (default
generate/work). PATH_PATCH.diff shows the only changes.
