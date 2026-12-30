# Q-CoRe | TASK 19 scientific audit

## Decision

Major revision before submission. The structural and mathematical checks support conditional, reproducible comparisons. A high silhouette score cannot identify the starting residue. Preserve the hypothesis set and require independent information before experimental assignments. The locally revised software draft is suitable for a second internal reading. No external acceptance or experimental validation is implied.

The baseline was 86bd061 and the revised local code is 65ac465. Three reviewers worked on the article, mathematics and structures. Their sessions ended at a usage limit after delivering the referee text and two executable audits. The coordinating reviewer completed the numerical checks, stress experiments, revisions and report. No remote update, manuscript data transfer, external backend edit or change to production scientific algorithms was made.

## Evidence and reproducibility

Run from a full checkout with the project interpreter and OPENBLAS_NUM_THREADS=1. Use the optional read-only backend only for integrated tests. The original verification and plots replayed without a tracked difference, but a controlled rate perturbation in a temporary copy exposed a false acceptance. The revised check computes both normalized factors, verifies archived errors, validates branch and physical units, and checks the exact scenario grids. Seven new archive tests and two physics controls passed.

    python -m docs.article.verify
    python -m benchmarks.math19
    python -m benchmarks.struct19
    python -m benchmarks.sensitivity19
    python -m docs.article.figures
    python -m benchmarks.figure19
    python -m docs.article.build
    python -m pytest -q -rx
    python -m benchmarks.report19

The strict negative-control run below deliberately exposes five discrepancies with the optional backend enabled.

    python -m pytest -q --runxfail tests/test_task01_baseline.py tests/test_task01_residues.py tests/test_peak13g.py

The 86bd061 pre-fix logs, first failed diagnostic ordering check, corrected tests, raw numerical comparisons and clean replay logs are in results/task_19. The original verifier trusted saved relative errors even when rates were changed. Recomputed errors and condition-specific mutation tests now reject the counterexample. One preliminary test expected the tight discrepancy diagnostic but balance validation fired first. Moving the recomputed bound check before the log check preserved both acceptance conditions.

## Assessment

See reviewer_article19.md for the original requests, reviewer_math19.md and reviewer_struct19.md for replay findings, and task_19.pdf for the full evidence. The article now separates eight rotations from 54 placements, quantifies shifts and includes off-bank tests. All six top-scoring results missed the generating entry for three synthetic targets tested twice. The observations are dependent. No experimental performance rate follows.

The conceptual comparison uses Beratan et al. (doi:10.1126/science.1656523), Tersoff and Hamann (doi:10.1103/PhysRevB.31.805) and Amyot and Flechsig (doi:10.1371/journal.pcbi.1008444). A head-to-head experimental benchmark remains open. No production change was made to the optional solver’s roundoff policy or to historical Alpha. Review a preregistered blind evaluation with independent landmarks and instrument metadata before interpreting specific molecular assignments.
