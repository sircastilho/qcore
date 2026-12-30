# Q-CoRe | Technical status and research plan

Daniel Castilho de Oliveira Neto (first author) · Filipe Camargo Dalmatti Alves Lima (advisor and scientific lead) · KonoLab

## 1. Readiness for scientific review

The public package supports reproducible structural analysis and synthetic map experiments. It can compare several orientations, entry residues and contact routes for the same probe location. Its strongest supported claim is that a proposed assignment can be tested for sensitivity to specified assumptions. No unique adsorption orientation, electron pathway, physical barrier, current map or enzyme-specific rate is established by these demonstrations.

### Completed foundations · Tasks 00–06

The baseline, historical implementations and independent reference tests are preserved. Primary and Studio share exclusive atomic partitioning with exact represented-coordinate ownership and a closed final maximum. Zero-span axes retain the requested slots and assign the selected coordinate to the last one. Zero-volume normalized descriptors are unavailable. The separate chemical selection expands every intersecting residue within the selected structural universe. Overlap across expanded selections is intentional.

PDB and mmCIF support includes explicit model and alternate selection, chain and insertion identifiers, source-row tracking, metal-site records and connectivity provenance. Deposited links, distance candidates and local proximity have different evidential status. Exports and transformations preserve traceability. The historical Alpha implementation is retained for comparison. The public 6IQZ benchmark exercises the pipeline across deposited components and structural selections.

### Image intake and scientific controls · Tasks 07–10

The project reads calibrated numerical CSV and NPZ maps with explicit units, directed sampling steps, masks and channel history. Image previews support region review. Publication illustrations alone cannot supply scanner calibration. Geometry, interface preferences and conditional rates are distinct outputs. Manuscript-specific analyses and raw acquisition material are outside this public package.

### Orientation and structural routes · Tasks 11–12

The software searches rigid poses and translations against projected outlines, retains near-optimal alternatives and optionally annotates the lower interface with adjustable hydrophobic and charge preferences. A separate upper probe rule selects an entry. Graph contacts can join nonbonded neighbors. All minimum-hop counts are distinct from recurrence among a limited number of example paths. Sensitivity studies include entry shifts, cutoff changes, conformers, partial visibility, tip profiles, aperture, lift and contact witnesses. The full set of equally near targets is retained.

## 2. Results and numerical interpretation

### Synthetic physical models · Task 13 through 13K

The rectangular barrier example at 1 eV incident energy, 1 eV excess and 0.50 nm width gave transmission 0.02355 versus 0.00596 for the bare exponential. Matching at interfaces matters. With adjacent noise correlation 0.8 the free-intercept synthetic slope interval covered 70.32% rather than its nominal 95% under an independence assumption. A 5% axial scale error reduced coverage to 16.49% even with the correct covariance.

Independent quadrature tested conditional directional factors. A shared energy grid changed per-pixel work as reorganization energy varied. The conductance inverse can have two admissible branches, an unbounded large-width limit at low signal and no solution above the ceiling. Separate gains introduced extra comparison outcomes in eight of 24 designed examples. The repository includes independent synthetic controls. The optional integrated rate backend is not distributed here.

### Matched structural comparisons · Task 14

For the four copper sites in 6IQZ we preserved all ties. Over 3,638 matched positions mean common target-set mass was 0.91880 across four contact profiles, 0.74971 across 13 weighting scenarios and 0.58424 across 65 scenarios including lateral shifts. The corresponding mean maximum pairwise total variations were 0.08118, 0.24945 and 0.41515. Missing neighbors excluded 233 resolved positions. In the separate highest-entry control 132 of 256 poses retained one target set across 30 perturbations. Fixed-frame area weighting and single-entry orientation results have different denominators.

### Integrated workflow and review · Tasks 15–16

The paired workflow creates poses.json, graph.json and summary.json with source hashes and per-pose statuses. A synthetic map search retained 54 poses with 12 distinct starting nodes. All 54 connected to the selected Cu601 target. Lys408 required four hops in the first pose and Val384 required five in the last. Each had two shortest routes. The desktop review displays the projected hull, disk, entry and target. The command line also supports unattended replay.

### Experimental application · Task 17

Secondary comparison of existing summaries was possible. Independent fitting of native measurements and experimental assignment of structural routes remain pending. Confidential materials and their numerical derivatives are excluded. The software article uses public coordinates and synthetic examples only.

## 3. Verification, provenance and limitations

### Regression status

On the tracked software snapshot the standalone suite passed 645 tests, skipped 31 and retained three historical expected failures. With the separate optional backend, 674 passed and five were expected failures. These runs overlap. The larger development checkout contains additional local tests and is not the release baseline. The exact numerical environment and article replay instructions are in docs/article/README.md.

Historical tests use Git objects from 3f54391daa59d2a6173150a5780585a40856c17f. An archive without history failed six tests and raised eleven setup errors. A subsequent full checkout exposed two missing synthetic controls, which were added before the final clean runs. Use a full Git checkout for regression work. The 14 benchmark checks hashes of four target arrays and one orientation table. This validates reuse of those snapshots, without independently reconstructing every upstream input.

### Open issues and decision boundaries

QC-028. An intermittent interpreter crash occurred during garbage collection. Repeated isolated, full and debug allocator runs did not reproduce it. Preserve the environment and native traceback if it recurs. No root cause is established.

QC-029. The optional inversion solver can merge distinct roots at the rounded maximum and admit values just above strict support. In 612 deliberately concentrated cases, 160 exceeded strict SI support while accepted. Two changed support during unit conversion. These counts cannot estimate typical prevalence. Show the original units, SI conversion and numerical boundary status together before interpreting such cases.

QC-031. Different poses and entry models can produce different structural assignments. A stable nearest set does not establish route identity. A separately validated spatial transform is needed to associate measured channels with residues.

The legacy volume estimator can overcount boundary voxels. The clipped integration candidate is isolated from production pending scientific approval. An expanded count per geometric volume is a composition descriptor. The historical grid discrepancy remains unresolved. Tested 5 by 5 by 1 builders give 25 cells. A 5 by 6 by 1 positive control gives 30. The latter cannot establish an original configuration.

## 4. Remaining work and acceptance criteria

### Priority 1 · Establish measurement provenance

Obtain original numerical maps, masks, directed lateral calibration, acquisition settings and native voltage sweeps under appropriate access controls. Distinguish differential conductance, finite-bias current divided by voltage and zero-bias model derivatives. Accept a dataset only when each analysis channel has traceable units, a source digest and a recorded transformation history. Keep private material outside the public repository.

### Priority 2 · Validate spatial registration

Test the orientation search on independently determined landmarks and held-out observations. Vary segmentation, tip geometry and measured calibration bounds. Preserve alternatives and an unconstrained comparator. Report how many positions lose support. Require a predeclared evaluation rule and distinguish appropriate rejection from apparent agreement on a cropped frame.

### Priority 3 · Test electronic hypotheses

Establish voltage conventions, electrode identity, temperature, contact widths, spectral assumptions and independent information on reorganization energies. Compare feasible branches with native data. Require explicit resolution of any assignment that changes across branches. Do not equate a shortest graph path with coupling. Review any physical parameter choice with the scientific lead.

### Priority 4 · Harden the software

Address QC-028 on recurrence and add user-visible boundary diagnostics for QC-029. Keep the historical comparator and strict reference checks. Benchmark larger maps, verify desktop rendering across supported platforms and provide a tested dependency matrix. Define a distribution strategy for optional integrations before claiming standalone kinetic reproducibility.

### Priority 5 · Prepare external scientific review

Rebuild the figures from a clean checkout, review the visibility and calibration assumptions, and check every published table against its declared sample set. Obtain scientific review of the volume model, kinetic assumptions, affiliations and article text. Record the reviewed revision before release. A public software commit does not constitute experimental validation, peer review or journal submission.
