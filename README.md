# Positive Net Returns and Steady-State Multiplicity in the Aiyagari Model: A Computer-Assisted Counterexample

Paper, certificates, verifier and replication material, release v1.0.0 (December 2026).

**Author:** Dawei Liu, Shanxi Normal University
**AI participation:** this work was produced with substantial participation of AI systems (Claude, Anthropic; ChatGPT, OpenAI). See [AI_DISCLOSURE.md](AI_DISCLOSURE.md). The paper has not been peer reviewed.

- Paper (PDF): [paper/main.pdf](paper/main.pdf); LaTeX source in [paper/](paper/)
- Preprint (alphaXiv AI Track): https://www.alphaxiv.org/abs/2612.aiyagari-positive-return-multiplicity

## Result
Walsh (2026) conjectures that negative net returns on saving are necessary for multiple steady states
in the Aiyagari (1994) model. The paper gives a counterexample. At

    beta = 3/10, gamma = 8, delta = 9/10, alpha = 684/1000, e = (1/20, 1), P_ii = 99/100, w = 1,

the Aiyagari economy has at least three steady states, in (R0,R1), (R1,R2), (R2,R3) with
R0 = 1+2^-10, R1 = 1.109375, R2 = 1.5, R3 = 2.25, and every steady state has R > 1+2^-10
(a strictly positive net return).

The computer part of the proof is 36 certificates:
- 32 interval certificates covering [0.703125, R0] without gaps; each proves that mean assets of
  every invariant distribution are below capital demand D(R) for every R in its interval;
- 4 point certificates giving the signs (-, +, -, +) of excess supply at R0, R1, R2, R3.

The analytic parts (exclusion of R < 0.7156, continuity, intermediate value theorem) are proved in the
paper's appendix, not by the computer. The parameters are far from any standard calibration; the
paper claims nothing about the empirical relevance of multiplicity.

## Layout
    run_verify.sh        one command: verify all 36 certificates and run the tamper tests
    verify/              the verifier (verify_cert.py) and the tamper tests (test_mutations.py)
    certificates/        the 36 certificates (.t18c, lossless xz) and MANIFEST.json (sizes, SHA-256)
    generate/            programs that produced the certificates; GENERATE.md says how to rerun them
    figure/              Figure 1 programs and the UNCERTIFIED numerical curve (CSV)
    tables/              program that builds Tables 1 and 2 from the verifier's results
    paper/               LaTeX source and PDF of the paper
    logs/verify_v2/      the reference full verification run (current verifier)
    logs/verify_v1_history/  a run of the earlier verifier version, kept for the record
    logs/clean_rerun_20261212/  re-verification from a clean copy in a fresh environment
    logs/final_script_check_20261212/  a full run of the current run_verify.sh
    REPRODUCIBILITY.md   what has and has not been reproduced, and by whom
    AI_DISCLOSURE.md     how AI systems took part in this work
    SHA256SUMS.txt       SHA-256 of every file (except itself)

"T18" in file names is the project's internal label for this result.

## Verify the existing certificates (no generation needed)
Requirements: Python >= 3.10 and NumPy. Nothing else. About 10 minutes on 4 cores.

    bash run_verify.sh            # 4 parallel jobs; logs go to logs/rerun_<timestamp>/
    bash run_verify.sh 8 mylogs   # 8 jobs, logs in <repository root>/mylogs/

The script can be called from any directory. A relative OUTDIR is taken relative to the repository
root; an absolute OUTDIR is used as given. The script refuses to start (exit code 2) if OUTDIR exists
and is not empty, so one folder never holds logs of two different runs.

The script runs the verifier with an empty environment and `python3 -I`. It prints `RESULT: PASS`
only if (1) every certificate's size and SHA-256 match MANIFEST.json, (2) every certificate passes
all checks in exact integer and rational arithmetic, (3) the 32 intervals cover [0.703125, R0]
without gaps and the four point signs are (-, +, -, +), and (4) all 13 deliberately corrupted
certificates are rejected. The theorem summary is the line starting with `# THEOREM` in
results.jsonl. To check one certificate by hand:

    cd verify && python3 -I verify_cert.py ../certificates/cert_1.5000000000_1.5000000000.t18c

What the verifier does and does not assume is stated in Appendix E of the paper. In short: every
float in a certificate is converted exactly to a dyadic rational, all tests are integer or rational
inequalities, NumPy is used only to decode arrays and for int64 arithmetic whose overflow is excluded
by an explicit bound checked before use; correctness of the Python interpreter and of NumPy integer
arithmetic is assumed.

## Regenerate the certificates from scratch
See generate/GENERATE.md. This is not needed to check the theorem. Certificates generated again on
another machine, operating system, NumPy version or floating-point environment may differ byte for
byte from the shipped ones, because generation uses floating-point arithmetic. A regenerated
certificate is acceptable if it passes the exact verifier; byte identity is not promised.

## Figure and tables
Extra requirements, only for these steps: Matplotlib (for the figure) and Numba (for the uncertified
curve). Reference versions: Matplotlib 3.11.2 and Numba 0.68.1 with NumPy 2.5.3 (VERSIONS.txt).

    cd figure && python3 compute_uncertified_curve.py . 800        # needs Numba; about 5 s
    cd figure && python3 make_figure1.py ../logs/verify_v2/results.jsonl uncertified_A_curve.csv
    cd tables && python3 make_tables.py ../logs/verify_v2/results.jsonl .

The grey curve in Figure 1 (uncertified_A_curve.csv) is an ordinary floating-point computation of
mean assets on a finite grid. It is NOT certified and its crossings with D(R) are NOT proven
equilibria. Only the certificate bounds and the shaded existence intervals are proven.

## Paper
    cd paper && latexmk -pdf main.tex

## Integrity
    sha256sum -c SHA256SUMS.txt

## Notes on the files
- The verifier and the certificates are byte-identical to the ones used in the runs recorded in logs/.
  Comments in the code and notes in logs/ refer to internal working documents and to two
  cross-model technical reviews ("Gate 1", "Gate 2"; see AI_DISCLOSURE.md). Those documents are not
  part of this release, and the code was not edited to remove the references, so that the files stay
  identical to the ones that were run.
- Two files had absolute paths of the machines where they were made replaced by placeholders:
  `logs/final_script_check_20261212/console.txt` (`<PKG_ROOT>`) and `generate/PATH_PATCH.diff`
  (`<PKG_ROOT>`, `<ORIGINAL_WORK_DIR>`). No program reads either file.
- logs/verify_v2/verifier_v1_v2.diff shows the change from the first to the current verifier; its
  file paths are those of the project's internal repository.

## Limits
See REPRODUCIBILITY.md. In short: all full verification runs were made by the executing AI agent
(internal reproduction); no independent third party has rerun the certificates yet.

## Citation
See CITATION.cff.

## License
Code (`*.py`, `run_verify.sh`) under the MIT License
(LICENSE); the paper, its LaTeX source, the certificates, the logs and the data files under
Creative Commons Attribution 4.0 International (LICENSE-CC-BY-4.0.md).
No third-party code or data is included. Quotations from cited papers in the paper are short and
attributed; the cited papers themselves are not redistributed.
