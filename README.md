# Q-CoRe

Q-CoRe (Quantum Coherence in Redox Enzymes) is a Python terminal application for exploring macromolecular structures and spatially resolved structural descriptors.

**First author:** Daniel Castilho de Oliveira Neto<br>
**Advisor and scientific lead:** Filipe Camargo Dalmatti Alves Lima

KonoLab — Knowledge-Oriented Numerical Observation Laboratory. See [project credits](AUTHORS.md) and [software citation](CITATION.cff).

## Scientific article and project status

[Read the English software article (PDF)](docs/article/Q-CoRe.pdf) · [Current results and remaining work](docs/PROJECT_REPORT.md) · [Printable project report](docs/PROJECT_REPORT.pdf)

The article covers whole-residue selection, structural registration, alternative contact routes, target-set sensitivity, and conditional transport models. [Reproduce its tables and Python figures](docs/article/README.md). Examples use public coordinates and synthetic controls.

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

## Partial images and atomic continuity (11D)

Use the following commands from the checkout with a calibrated map and a paired region from the preview. Omit the region for the entire valid field. The partial mode uses a fixed bank without surface scoring, broadening or refinement.

```sh
./qcore orient input.pdb poses.json --image map.csv --profile profile.json --threshold 0.5 --roi region.json --partial constraints.json --samples 1024 --seed 11 --scope protein-metals
./qcore channels input.pdb routes.json --alignment poses.json --disk 0 0 0.35 --target-row 9342 --scope protein-metals --continuity -k 2
```

The example disk uses nm and row 9342 applies only to the benchmark 6IQZ PDB. Replace both for other data. Start with `{"min_coverage":0.5}` for the observed-area comparator. To constrain poses add a `landmarks` object with file digests `structure_sha256` and `map_sha256`, distinct selected `source_rows`, corresponding calibrated `xy_nm` pairs, positive `rms_nm` and a nonempty `provenance` string. Use separately supported correspondences. File checks cannot verify scientific independence. Compare against unconstrained poses. A valid search can return no eligible pose.

Read `continuity_by_start_row` for fixed-terminal geometric lengths in Å. Missing internal connections remain unresolved. The optional Python iterator `qcore_conformations.single_alternates(structure)` yields the default and then one switch at a time. See `benchmarks/conformations12d.py` for the fixed-entry comparison.

## TASK 11E — Contact and projection sensitivity

Run python -m benchmarks.oracle11e, benchmarks.cutoff11e, benchmarks.badlabels11e and benchmarks.joint11e separately using the same python -m prefix in the research checkout. Results describe the selected public structure and synthetic projections. The number of shortest routes depends on the cutoff and projected entry.

## TASK 11F — Structural alternatives

The local research benchmarks include contact persistence, graph redundancy and rigid orientations. Run python -m benchmarks.persistence11f from the research checkout to map twelve fixed starts. Structural alternatives do not establish conductance.

## TASK 11G — Four copper maps

In the research checkout run python -m benchmarks.maps11g to generate synthetic four-copper maps. Run python -m benchmarks.pose11f before python -m benchmarks.factor11g for paired scenarios. Read maps.npz as ascending y, x, then Cu601 through Cu604. Minimum hops are structural descriptors only.

## TASK 11H — Finite probe geometry

Run python -m benchmarks.probe11h and then python -m benchmarks.visible11h from the research checkout for synthetic first-contact and projected area maps. Surface height, instrument resolution and electronic contrast are distinct. See reports/TASK_11H.md.

## TASK 11I — Aperture and distance weighting

Research benchmark 11I uses projected area weighted by vertical separation. After probe11h and visible11h run python -m benchmarks.weights11i. Read reports/TASK_11I.md for array axes. Values are synthetic geometric descriptors.

## TASK 11J — Probe body and metric sensitivity

Run benchmarks.compare11j as a Python module after benchmarks.probe11h. Projected-area fractions are structural scenarios. See reports/TASK_11J.md.

For a fresh reproduction use the module order in benchmarks/replay12g.py. Run benchmarks.area11h before benchmarks.visible11h because the latter checks seven control areas against area.json. Existing result directories can mask this dependency.

## TASK 12G — Target sets and reproducibility

Use python -m benchmarks.targets12g after 11J and maps11g. Local research replay is python -m benchmarks.replay12g. It verifies a working-tree snapshot using the installed interpreter and a local manifest, not GitHub.

## TASK 13 — Synthetic attenuation limits

Research-only comparison: run python -m benchmarks.attenuation13, then python -m benchmarks.oracle13 and python -m benchmarks.identifiability13. See reports/TASK_13.md. These synthetic cases do not supply calibrated molecular parameters.

## TASK 13B — Synthetic calibration and curvature

See reports/TASK_13B.md for the synthetic calibration and noise controls. Axial step and lateral pixel pitch are distinct.

## TASK 13C — Conditional coverage

See reports/TASK_13C.md for synthetic interval coverage and calibration assumptions.

## TASK 13D — Conditional rate crossings

The 13D research benchmark separates changes in a synthetic signal and a transfer multiplier. See reports/TASK_13D.md for the independent and optional backend paths.

## TASK 13E — Directional balance

Run python -m benchmarks.oracle13e for independent synthetic equilibrium checks. The adapter comparison in benchmarks.balance13e requires the optional backend.

## TASK 13F — Shared energy grids

Run python -m benchmarks.grid13f with the optional backend to compare heterogeneous and isolated synthetic rate maps.

## TASK 13G — Inversion ceiling

Run python -m benchmarks.oracle13g for the synthetic peak inversion reference. Near the ceiling the optional backend can merge distinct roots.

## TASK 13H — Unit scaling at the ceiling

Run python -m benchmarks.support13h with the optional backend to audit synthetic conductance scaling and inversion support across S, uS and nS.

## TASK 13I — Inverse sets

Run python -m benchmarks.interval13i for synthetic normalized conductance bands and separate width ranges in eV.

## TASK 13J — Conditional ordering

Run python -m benchmarks.orders13j to compare conditional order across synthetic conductance bands with a common rate multiplier.

## TASK 13K — Joint support

Run python -m benchmarks.gain13k for synthetic joint calibration controls.

## Paired review (Tasks 14–16)

Run `python -m qcore_review` in a desktop session with Tk and Matplotlib. Choose **Load synthetic 6IQZ**, select a new folder name and click **Run analysis**. The probe disk stays in the map frame when switching poses. The target star is the projection of the selected source atom. Pose counts depend on sampling. A structural contact does not establish electron transfer.

For command-line use, choose a new output folder for each analysis.

```sh
B=benchmarks/synthetic/task_11
python -m qcore_pair benchmarks/structures/6IQZ/6IQZ.pdb \
  "$B/footprint.csv" "$B/profile.json" trial15 --threshold .5 \
  --disk 0 0 .35 --target-row 9342 --surface "$B/surface.json" --contacts
```

Replace all demonstration values for other data. Use PDB or mmCIF and a numeric CSV or NPZ with a JSON profile specifying the observable, units, processing history, and directed pixel-center origin and steps. The optional surface file scores alternatives separately. The model index starts at zero. Target rows refer to source records, not atom serials. The default selection contains standard amino acids and metal ions. Disk coordinates and radius use nm. Contact cutoffs use Å. An illustration alone cannot specify lateral calibration.

Inspect `summary.json` for entries and statuses, `poses.json` for transformations and `graph.json` for structural paths. Keep all three local for sensitive inputs. Use `python -m benchmarks.stability14` for the separate fixed-grid 6IQZ comparison with pinned inputs. Reproducing historical regression tests requires a checkout containing the baseline Git objects.

## Internal scientific audit (Task 19)

[Audit report](reports/task_19.pdf) · [Referee assessment](reports/reviewer_article19.md) · [Reproduction](docs/article/README.md)

The original synthetic example yielded 54 rotation–translation pairs from eight rotations. In a separate three-target challenge with two nested banks, the maximum-overlap candidate missed the generating entry in all six searches. Alternatives included the generating residue in five. These are designed geometric controls with dependent samples. The results do not estimate experimental accuracy. The audit adds negative tests for stale numerical evidence and leaves the production geometry and kinetics unchanged.

## Task 19B — Interface sensitivity

See the [interface sensitivity study](reports/TASK_19B.md) for synthetic orientation and residue recovery controls. The ten fixed scores all missed the central entry in the six original searches. No production scoring change.

### STM contrast research plan

The [inverse optimization protocol](docs/STM_INVERSE_OPTIMIZATION.md) separates the 2XLL literature hypothesis from the synthetic 6IQZ audit. It specifies candidate electronic maps, radial and angular comparisons, held-out prediction and group attribution. Experimental interpretation remains pending.
