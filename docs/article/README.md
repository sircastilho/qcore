# Q-CoRe software article

[Read the paper](Q-CoRe.pdf) · [Project status and open work](../PROJECT_REPORT.md) · [Printable report](../PROJECT_REPORT.pdf)

Daniel Castilho de Oliveira Neto is first author. Filipe Camargo Dalmatti Alves Lima is advisor and scientific lead. This is an English technical draft. The public analysis uses [6IQZ](https://www.rcsb.org/structure/6IQZ) and explicitly synthetic inputs.

## Rebuild from the repository root

Use an isolated Python environment. The audited workstation used Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1, Biopython 1.89, Matplotlib 3.11.2 and Typst bindings 0.15.2. These versions describe a tested configuration, not minimum requirements. Install Tk for desktop tests and Liberation Sans for matching typography.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install numpy scipy biopython matplotlib pandas requests pillow pytest typst
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python -m docs.article.verify
python -m benchmarks.math19
python -m benchmarks.struct19
python -m benchmarks.sensitivity19
python -m docs.article.figures
python -m benchmarks.figure19
python -m docs.article.build
python -m pytest -q
```

Use a full checkout with the original 3f54391 commit accessible for historical tests. The two plotting scripts generate all four article figures in Python, writing PDF and SVG pairs in plots/. The build script compiles article.typ and the Markdown project report with Typst. It does not fetch external references. Figure data, rather than PDF binary identity across platforms, are the comparison target.

## Evidence boundaries

- Figure 1 uses twelve synthetic sites specified in figures.py. The half-open face and whole-residue logic also have separate production regression tests.
- Figure 2 and Table 1 start from the four 12G target distributions pinned in benchmarks/stability14_inputs.json. The pose comparator starts from factor.json. Verification writes local Task 14 outputs and checks the matched means, masks and pose totals.
- Figure 3 uses the 13I and 13K synthetic cases. Table 2 is recomputed from the public structure and synthetic silhouette in a fresh temporary directory. No unpublished images or experimental spectra are needed.
- evidence/independent.json records the earlier scalar target aggregation checks. evidence/balance.json and evidence/support.json are preserved synthetic solver comparisons. Verification independently checks the directional factors and strict support. It does not rerun an optional backend, reconstruct all upstream distributions, or establish experimental validation.
- The stand-alone test count excludes integration checks requiring a separately supplied backend. The public package does not install that backend. The study makes no assumption that such access is available.


## Task 19 review amendment

The historical reference is Git revision 86bd061. The review is local. The original test totals in the article refer to that snapshot. Run the commands above in order. The sensitivity controls read the matched maps produced by article verification. Their target rasters use independent Delaunay membership on the same projection assumption. The angular error compares the full 3D rotations. The probe disk stays at the generating centroid even when the fitted translation changes.

The verification checks both the historical discrepancy reconstructed from stored factors and a separate numerical tolerance of 1e-11 against fresh quadrature. It tests completeness of the case grid and provenance of unit conversion. A stored solver response is evidence of an earlier run. It is not a fresh evaluation of the optional backend. The independent structural audit recomputes entries, contact edges and shortest path counts. Its raw-record rules are specific to this single-model benchmark.
