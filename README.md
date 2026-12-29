# Q-CoRe

Q-CoRe (Quantum Coherence in Redox Enzymes) is a Python terminal application for exploring macromolecular structures and spatially resolved structural descriptors.

**First author:** Daniel Castilho de Oliveira Neto<br>
**Advisor and scientific lead:** Filipe Camargo Dalmatti Alves Lima

KonoLab — Knowledge-Oriented Numerical Observation Laboratory. See [project credits](AUTHORS.md) and [software citation](CITATION.cff).

## Orientation and contact audit

[Orientation](reports/task_11.pdf) · [Structural routes](reports/task_12.pdf) · [Joint audit](reports/task_11B.pdf) · [Visibility and contact evidence](reports/task_11C.pdf)

The four reports use synthetic tests and public structural coordinates. Test totals in the reports describe the original development environment. This repository excludes restricted research workflows and their inputs.

## Current capabilities

- Load local PDB or mmCIF structures or download them by PDB identifier.
- Search by atom and residue attributes and coordinate ranges. Compute axis-aligned bounding boxes and query atom pairs within a distance cutoff.
- Subdivide a bounding box into a three-dimensional grid and optionally expand selected atoms to whole residues.
- Export search results and selected coordinates, including tabular formats, PDB/mmCIF and per-residue XYZ variants. The optional STACK layout translates residue centroids along the X axis.
- Use optional PyMOL integration for structure display, grid boxes, picks, ligands and B-factor coloring. The optional Tkinter control opens a local file dialog.
- Explore a geometric graph-path heuristic from the terminal. Its output has no established interpretation as an experimental electron-transfer pathway.

## Install and run

Use an isolated environment. TASK 00 exercised the terminal entry points with Python 3.14.10, NumPy 2.5.5, pandas 3.1.2, Requests 2.34.2, SciPy 1.18.1 and Biopython 1.89. A minimum supported Python version and locked environment remain to be established.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install numpy pandas requests scipy biopython pillow matplotlib
python qcore.py
```

On Windows, use the activation command for your shell. At startup select Portuguese or English, then a PDB code or a local structure file. Tkinter may require separate platform availability and a graphical display. If the file dialog fails, enter the local path at the terminal prompt. PyMOL must be importable in the same Python environment for visualization. Excel export requires an appropriate pandas writer engine for the selected format.

| Path | Purpose |
|---|---|
| `qcore.py` | Primary terminal entry point. |
| `qcore_studio.py` | Alternate terminal entry point. The current source differs from the primary script only in its module docstring. |
| `qcore_alpha.py` | Legacy terminal implementation with a remote input path and different partition semantics. |
| `reports/TASK_00_SOFTWARE_INVENTORY.md` | Source and runtime inventory with reproduction instructions. |
| `SCIENTIFIC_ISSUES.md`, `DATA_INVENTORY.md` | Open investigations and data provenance. |

## Scientific scope

The current pipeline computes structural and geometric descriptors. Deposited connectivity, distance-based proximity, cell membership and physical mechanisms carry different evidence requirements. CSV/NPZ map intake and offline paired previews are available. Validated automatic experimental registration remains pending. Consult the issue registry before using grid or residue results as quantitative evidence. No bundled automated test suite or structure fixture was found at the baseline.

The original bilingual README remains in Git at `3f54391:README.md`. See `LICENSE` for the MIT license.

[Public structure archive](https://www.rcsb.org/)

## Geometric partition and whole-residue selection

Q-CoRe supports two complementary operations. The geometric partition supplies cell bounds and atom memberships. Whole-residue selection uses atoms intersecting a cell to include complete selected residues for chemical characterization. A residue spanning several cells may appear in each expanded selection. Its atoms may extend beyond the geometric box. Use exclusive geometric assignments for atomic conservation and unique composition, and identify expanded descriptors by their selection scope. The current residue key and numeric boundary behavior have documented limitations.

The TASK 01 reference and tests are validation tools. See [the audit](reports/TASK_01_SPATIAL_PARTITIONING.md), [the validation record](reports/TASK_01_VALIDATION.md) and [the executed notebook](notebooks/01_Spatial_Partitioning_Validation.ipynb).

## Validated production geometry

Primary and Studio delegate their grid implementation to `qcore_spatial.py`. The launch commands are unchanged. The historical `qcore_alpha.py` uses its original grid semantics and is unsuitable as the validated production entry point.

Primary and Studio use half-open internal cells and include the global maximum in the final cell. A zero-span axis retains its requested indexing slots, with all selected coordinates on that axis assigned to the final slot. CSV output identifies zero spans and any positive-width axes whose displayed endpoints coincide. Volume-normalized values are blank when unavailable.

Statistics export records `selection_scope`, exclusive and expanded atom counts, distinct residue keys, expanded bounds, expansion factor, multiplicity histogram and neighboring-cell Jaccard similarities. The legacy `density_atoms_per_A3` column is populated only for exclusive geometric output. Use `expanded_atoms_per_geometric_A3` for the expanded count per original box volume. The production positive-volume van der Waals sampler is a legacy estimate with known limitations. The clipped-voxel candidate is evaluated separately.

See the [implementation report](reports/TASK_01B_IMPLEMENTATION.md), [validation report](reports/TASK_01B_VALIDATION.md) and [executed notebook](notebooks/01B_Production_Spatial_Partitioning.ipynb).

## Molecular identity and export provenance

Current entry points select the first deposited model by default. For programmatic selection, call `converter_estrutura_para_atomos(structure, model_id=..., altloc=...)` with a zero-based model index and an optional alternate label or a source-row-to-label mapping. Chain filters support `auth:<id>` and `label:<id>` selectors. The terminal prompts for a model when several are present and uses automatic conformer selection. Automatic selection works at residue scope, preserving common blank-location atoms without mixing competing locations. Occupancy and excluded-record provenance are retained. Canonical keys distinguish structural source, model, hetero identity and both mmCIF namespaces.

Per-residue XYZ filenames include unique numbered residue indices. XYZ, transformed STACK, PDB and mmCIF exports write an adjacent `.identity.json` row mapping. Format files follow their own representational limits. Grid CSV writes an adjacent `.membership.json` mapping both cell assignments to the original atom universe. Viewer data come from selected in-memory coordinates. See the [identity audit](reports/TASK_02_MOLECULAR_IDENTITY.md) and [validation report](reports/TASK_02_VALIDATION.md).

## Metal centers and coordination environments

Primary and Studio offer terminal option **20** for metal environment analysis. The selected structural universe is taken from the current import. Enter optional pair-specific geometric cutoffs (for example `CU:N:2.5,CU:S:2.8`), grid dimensions, and a neighboring-residue radius. Export the resulting metal record to JSON; optionally select a center to export an original-coordinate mmCIF fragment with a canonical identity sidecar.

The shared `qcore_metal.py` analysis distinguishes deposited connectivity, geometric donor candidates and generic proximity, including longer contacts. Use the criteria records to assess screening sensitivity. The output includes geometry descriptors, evidence-qualified metal clusters and cell membership, and complete selected coordinating residues. The legacy physical occupancy estimator is unvalidated for quantitative physical interpretation. Further chemical interpretation and fragment preparation require approved methods.

See the [scientific method](reports/TASK_03_METAL_COORDINATION.md) and [validation](reports/TASK_03_VALIDATION.md).

To reproduce TASK 03 in the scientific environment, run `python -m benchmarks.task_03_validate` followed by `python -m benchmarks.task_03_figures` and `python -m pytest -q -rx`. The [executed notebook](notebooks/03_Metal_Coordination_Validation.ipynb) and [review PDF](reports/task_03.pdf) include limitations and provenance. The qcore.metal.v1 JSON is the evidence record for exported fragments. Keep it with the mmCIF and identity sidecar.

### Coordinate audit

Run `python -m benchmarks.task_04_validate` for the labelled synthetic pose, inverse and fixed-grid export checks. The pose API is a benchmark. Production coordinate and grid identity sidecars now distinguish derived positions from input positions. See [TASK 04](reports/task_04.pdf).

### Orientation uncertainty

Run `python -m benchmarks.task_05_validate` to compare 120 synthetic pose hypotheses. The [TASK 05 report](reports/task_05.pdf) documents scale, noise and resolution effects. These controls do not implement experimental registration.

### 6IQZ structural benchmark

Run `python -m benchmarks.task_06_validate` from the checkout with the local Git baseline and archived public deposits. See [report](reports/task_06.pdf), [notebook](notebooks/06_6IQZ_Validation.ipynb) and [cell table](results/task_06/cells.csv). The benchmark uses the deposited frame and preserves waters. The optional documentary comparison requires authorized local CSVs. Keep its output and associated reports private.

### Map interoperability

The Python API in qcore_maps.py imports numeric CSV or named NPZ channels with explicit units and directed pixel-center calibration. Run `python -m benchmarks.task_07_validate`. See [usage and metadata](reports/TASK_07_MAP_INTERFACE.md), [executed notebook](notebooks/07_Maps_Validation.ipynb) and [technical report](reports/task_07.pdf). Checks are synthetic. No experimental registration or instrument-specific reader is claimed.

The [private TASK 07A audit](reports/task_07A.pdf) distinguishes archived STM illustrations from original measurements and reconciles historical structural residue labels.

See the confidential [TASK 07B geometry report](reports/task_07B.pdf) for rendered contour sensitivity and fixed structural comparisons. Reproduction requires authorized local TIFF files.

The [TASK 07C report](reports/task_07C.pdf) evaluates multiple projections of 6IQZ on rendered contours. Run `python -m benchmarks.task_07C_validate` with the authorized local sources. This is an exploratory benchmark only.

### Exploratory surface preferences

Open the confidential [offline controls](reports/task_07D_panel.html) in a browser or see [TASK 07D](reports/task_07D.pdf). The generic numeric API requires only NumPy. Supply nonnegative surface gaps as the third coordinate, exposed areas, hydrophobic labels and signed site indicators.

```python
from qcore_surface import Surface, score

surface = Surface(charge=-0.8, hydrophobicity=0.6, center_nm=(0, 0), sigma_nm=1)
example = score([[0, 0, 0], [1, 0, 1]], [1, 1], [1, 0], [1, -1],
                surface, iou=0.6, weights=(1, 5, 5))
```

Omit both patch parameters to model uniform hydrophobic preference. These scores have no physical energy units.

### TASK 07E | Optional STM calculations
Use qcore_stm.discrete_rate(V, delta_g, lambda_ev, temperature_k) for a discrete pair.
For conditional pixel rates use a compatible local landauer_marcus package with NumPy 2.
Set LM_SRC to its src directory and run from this root.
```bash
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD:$LM_SRC" python -m benchmarks.stm_example
```
See reports/TASK_07E.md for input conventions. No GUI or automatic registration.

### TASK 07F | Rectangular scan windows
Use qcore_window.load_window(path, metadata, profile) with the metadata and profile conventions in tests/test_window.py. See reports/TASK_07F.md. The literature example is intentionally incomplete.

TASK 07G. Run python -m benchmarks.compare_07g with the TASK 07E environment for synthetic EA18 comparisons only. See reports/TASK_07G.md.

TASK 08A. With the TASK 07E environment run python -m benchmarks.heterogeneous. rate_map accepts aligned positive scalar or per-pixel tip_ev, transfer_scale and lambda_ev. See reports/TASK_08A.md.

### Two-file preflight
Run `python qcore_intake.py image.png molecule.pdb` to print a JSON assessment.
Use Pillow for PNG, JPEG and single-frame TIFF. CIF and single-frame XYZ are supported.
For numeric CSV or NPZ add `--profile profile.json` containing load_map keywords
such as `{"metadata": {...}, "key": "signal", "mask_key": "valid"}` for NPZ.
See tests/test_intake.py and reports/TASK_08B.md. No alignment or rates are inferred.

### Offline paired preview
Run `python qcore_preview.py image.png molecule.pdb review.html` with a new output path. Numeric CSV/NPZ uses the intake --profile option. Open locally, drag a rectangle and save JSON. Restore with `roi_mask(record, inspect_pair(...))` from qcore_preview and intersect with source validity. Keep embedded data private.

TASK 08C1. Regenerate old standalone previews to apply gesture fixes. Browser checks and replay instructions are in reports/TASK_08C1.md.

TASK 08C2. See reports/TASK_08C2.md for supervised case intake, limitations and reproducibility. The current local working tree contains modules absent from the historical Git baseline.

TASK 08D. Restricted document controls are for local review only. See the confidential report for reproduction. No clinical or experimental inference is automated.

TASK 08E. Restricted structural reconstruction. Consult reports/TASK_08E.md before using the candidate table.

## TASK 09 — Manuscript review

For the local manuscript review workflow see reports/TASK_09.md. Private documents and results are restricted to local author review.

## TASK 10 — Software methods article

See reports/task_10.pdf for the English software methods article with public and synthetic demonstrations.

## Candidate orientation and residue routes

On Linux run `./qcore` for Primary, `./qcore studio` for Studio, or `./qcore demo` for the complete synthetic demonstration in a new output folder. The demo writes summary.txt, poses.json and graph.json. The launcher probes QCORE_PYTHON, .venv, the local Q-CoRe environment and python3. Run `./qcore orient --help` and `./qcore channels --help` for custom inputs.

Two local commands connect calibrated maps to candidate structural routes. Run from the root with new output filenames. This example uses a synthetic silhouette of a public structure.

```sh
p=benchmarks/structures/6IQZ/6IQZ.pdb
d=benchmarks/synthetic/task_11
python qcore_workflow.py orient "$p" poses.json --scope protein-metals \
  --image "$d/footprint.csv" --profile "$d/profile.json" --threshold 0.5 \
  --surface "$d/surface.json" --samples 128 --seed 11 --tolerance 0.10
python qcore_workflow.py channels "$p" graph.json --scope protein-metals \
  --alignment poses.json --disk 0 0 0.35 --target-row 9342 -k 5
```

Use PDB or mmCIF, one model, CSV or NPZ, and a load_map profile in nm or angstrom. Use --roi with a saved paired preview rectangle. The foreground is the valid region at or above threshold. The disk is in physical x, y and radius in nm. Include --refine for multiscale angular search. The centroid still moves on the pixel lattice. Use --broadening for effective dilation in nm. This is a convex silhouette model, without a physical tip response. Omit --surface for geometry alone. Supplied preference weights act only on retained candidates and use the binary-128-v1 labels described in reports/TASK_11.md.

Run channels without endpoints to inspect nodes and source rows. Alternatively specify --source-row and --target-row for direct graph searches. These are source record rows, not atom serials. Both stages must use the same structure, model and scope. Default all includes waters and other components. The protein-metals filter retains standard amino acids and metal ions. The graph option --dry removes water vertices. Contact cutoff defaults to 4 Å. The disk proxy uses the highest standard amino acid site in positive z, ignores shielding by other components and leaves empty disks unassigned. Choose distinct endpoints. Coincident endpoints are flagged as already_at_target for that pose.

Use minimum for counts across every shortest path, paths for up to k examples, recurrence for internal occurrences in that subset and sensitivity for hop count after deleting one internal vertex. No electronic weighting, rate prediction or experimental channel claim follows from this graph.

## TASK 11C — Visibility and contact evidence

Use ./qcore channels molecule.pdb new.json --contacts for supplemental atom-level evidence. Orientation JSON now includes visibility and spread relative to the geometric winner. Warnings identify possible clipping at foreground boundaries. Missing warnings do not prove a complete field. Preserve annotations alongside the original graph and records.
