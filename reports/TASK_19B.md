# Interface sensitivity and orientation recovery

[Scientific report](task_19B.pdf) · [Fixed plan](../benchmarks/protocol19b.md) · [Ledger](../results/task_19B/candidates.csv) · [Scores and diagnostics](../results/task_19B/results.json)

## Interpretation

Ten fixed rules failed to recover the central entry in all six original searches. The correct entry was available in five pools. Once the generating rotation was added, nine rules recovered six central entries each and the strong rule recovered four. Of those 58 correct winning calls, 40 remained correct at all five probe positions. All 12 pools contained conflicting central entries. These are repeated evaluations of three synthetic masks. No hit fraction estimates experimental accuracy.

The baseline combined score uses a uniform negative substrate and a hydrophobic preference. It selects Tyr169 or Pro423 instead of Pro263, Gln182 instead of Arg75 and Pro23 instead of Gln22. See the PDF for translation ties, sign reversal, alternative His labeling, Cu cover and equations. The imposed weights have no calibration to an actual surface.

## Reproduction

Use the project environment from the Git root. Keep the Python versions in the report for exact replay. The integration suite additionally needs the existing optional backend on PYTHONPATH. It is unnecessary for the scientific calculation.

```sh
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python -m benchmarks.interface19b
python -m pytest -q -rx --tb=short -p no:cacheprovider
python -m benchmarks.plot19b
python -m benchmarks.report19b
```

Install no new system dependencies. The report builder needs the Python typst binding. The two data files are replaced separately. Finish regeneration before reading either. The initial parallel run in d500918 read a partial ledger. Initial and revised logs are retained. Detached replay at 9212010 regenerated both files byte for byte. Tests passed in standalone (663 passed, 31 skipped, 3 expected failures) and integrated modes (692 passed, 5 expected failures).

## Ledger

10,078 rows across twelve pools. A group suffix of plus marks supplying the true rotation. Within each group id is the stable tie order. The scalar-last quaternion maps centered input sites to rotated sites. Coordinates x and y and center error shift are in nm. Angular error deg is in degrees. The score adds the dot product of the JSON model vector with columns h, patch, q and alt to iou. The tips column lists center, +x, −x, +y and −y. Labels abbreviate a single chain and model. Copper rows refer to deposited source rows. The exact coordinates and probe centers can be reconstructed from the tracked PDB and JSON. No measured STM channels are included.

## Readiness

Internal diagnostic complete. Keep unique assignment and channel claims pending. Next test independent landmarks in a blind synthetic challenge with predeclared orientation, entry and abstention metrics. Preserve all tied candidates and separate sampling coverage from ranking quality.
