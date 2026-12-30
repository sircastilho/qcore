#include "style11.typ"
#set document(title:"Q-CoRe | Transferring visible residue weights to copper target sets")
#tag[TASK 12G   /   STRUCTURAL MAPPING AND LOCAL REPRODUCTION]
= Which copper assignments survive a change of metric?
#note[*The flat probe is a null control.* Its target-set distribution is unchanged on replacing vertical gaps by Euclidean distances. The sharp cone shows the largest average change. Tied targets retain most of the weight for all four profiles.]
#image("figures/task_12G/targets.pdf",width:100%)
#cap[*Figure 1.* Total variation between copper-set distributions. Top row compares vertical and Euclidean gaps at first contact. Bottom row compares Euclidean weighting before and after a 0.10 nm lift. Axes in nm relative to the selected centroid. Gray is outside the matched sample and the scale saturates at 0.10.]
== Fixed frame
Use public 6IQZ v2.2 chain A, model 1, default conformers, 535 amino-acid nodes and four individual coppers. Two nodes share a contact when heavy atoms have positive separation at most 4 Å. Preserve unbonded contacts. Minimum hop counts agree for every start with other copper intermediates allowed or barred. Multiplicities may differ and are not used as weights.
Scan an 81 × 81 grid at 0.10 nm pitch. Use 3,871 common resolved positions only. The nine extra 11J edge solutions apply to the flat profile and are excluded from paired comparisons. Use a 0.35 nm aperture and 0.01 nm projected-area midpoint samples. Flat and hemispherical profiles have 0.35 nm radius and upward shafts. Cones use 30° half-angle, either sharp or with 0.35 nm apex radius.

#start("02   /   SET-VALUED TARGETS","Keeping every tied target together")
Each visible sample contributes its projected area times $exp(-beta d)$ to its residue. Here $d$ is the sample clearance in nm. Normalize the sums to residue fractions $p_r$. Use a common inverse length of 10 per nm for the weighted scenarios and zero for the area-only comparator. These are synthetic sensitivity parameters.
Let $W_r$ be the full set of coppers reached in the fewest graph steps from entry r. A missing connection to every copper gives the empty set. Aggregate mass on each of the 16 possible subsets, including that empty set.
$ M(S) = sum_(r:W_r=S) p_r, quad V(M,N) = 1/2 sum_S abs(M(S)-N(S)). $
No weight is split between tied coppers. Preserve unreachable mass for each target separately. Average hop counts condition on reaching that target. If no mass reaches it, the mean is undefined. Here all starts reach all four coppers.
#tab((1.4fr,1fr,1fr,1fr,1fr),hd[Tip],hd[Area to vertical],hd[Vertical to Euclidean],hd[Lift change],hd[Tied mass],
[Flat],[0.22008],[0],[≈0],[68.96%],
[Sphere],[0.20433],[0.01129],[0.00774],[68.30%],
[Cone],[0.19170],[0.03790],[0.00667],[67.18%],
[Rounded],[0.20541],[0.01310],[0.00570],[68.35%])
#cap[*Table 1.* First three numeric columns give mean total variation over the same 3,871 positions. Final column gives mean mass of sets containing at least two targets for Euclidean weighting at first contact. The area-only comparator has 66.90% tied mass.]
== Why some changes disappear
The triangle inequality implies that total variation cannot increase when entries with identical target sets are combined. In particular, swapping weights between two residues tied to the same coppers can leave the target distribution unchanged. For the cone, the mean metric effect drops from 0.10278 at residue level to 0.03790 after aggregation. In 1,004 positions the target-level change exceeds 0.05. No physical significance threshold is implied.
#note[*Limits.* These results are conditional on the frame, graph, selected conformers, aperture and tip. They do not identify a copper redox state, joint occupancy, conductance or transmission probability.]

#start("03   /   LOCAL AUDIT","Rebuilding from an empty output tree")
Two preliminary runs failed. First, the visible-area check expected an existing area.json. The corrected sequence regenerates the seven local controls before the full map. Second, the stored heterogeneous toy result predated a numerical fix. It differed at the last decimal places. The original result was retained and regenerated from the corrected implementation. Numerical equality checks were kept strict.
== Isolation and evidence
The replay copies the local Python dependency closure and the public structure to a temporary folder. It removes the inherited Python search path, disables user packages and uses a separate Matplotlib cache. It reuses the installed project interpreter and libraries. No previous numerical result is supplied. The comparison manifest supplies expected digests only. A tracked checkout alone cannot reproduce this analysis. Twenty of the 32 input paths are untracked and tracked sources may contain local changes.
== Reproduction
Use the project Python environment, then run these commands from the working tree with the 11J comparison manifest. The report requires the Typst binding.
```
python -m benchmarks.targets12g
python -m benchmarks.replay12g
python -m benchmarks.oracle11g
python -m benchmarks.verify12g
python -m pytest -q
python -m benchmarks.report12g
```
Rebuild prerequisites in the module order recorded in benchmarks/replay12g.py if starting without local results. Input hashes, interpreter version, preliminary logs and numerical results are in results/task_12G. The generated arrays preserve all 16 masks and target-specific missing mass.
== Validation and decision
The synthetic controls include 100 randomized comparisons (seed 1207), partial or total disconnection, ties, invalid shares and rejected source changes. Independent calculations and replay outcomes are recorded below.
#note[All 16 specified 11J outputs and four 12G array bundles matched after isolated regeneration. A separate scalar review using the 11G integer reference confirmed 46,452 comparisons. Maximum mass error was below 4 × 10⁻¹⁶. Standalone 568 passed with 17 optional skips. Integrated 585 passed. Three historical expected failures remain in both.]
The technical review supports conditional structural analysis. It does not establish release readiness of the tracked version. The next stage may compare electronic models on synthetic references. Assigning calibrated parameters to a real system remains a scientific decision.
