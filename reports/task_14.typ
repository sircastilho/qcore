#include "style11.typ"
#set document(title:"Q-CoRe | Stability of copper target sets")
#tag[TASK 14   /   STRUCTURAL SENSITIVITY]
= How much of a copper assignment survives?
#note[*At 3,638 matched positions*, the mean common mass fell from 91.88% across probe profiles to 74.97% across weight models and 58.42% after including lateral offsets. These are structural weights on whole target sets. A stable set may contain several copper sites and multiple routes.]
#image("figures/task_14/maps.pdf",width:96%)
#cap[*Figure 1.* Public 6IQZ v2.2 chain A, model 1. Synthetic probe scenarios in the deposited orientation, coordinates relative to the selected centroid. Top, mass shared across all scenarios. Bottom, largest pairwise total variation. Gray marks incomplete comparisons. Each column includes the preceding scenarios.]
== Matched controls
Use 535 amino acids and four copper sites. Connect heavy atoms at positive distances up to 4 Å, including nonbonded contacts. Entry residues contribute projected area, optionally weighted by an exponential decay of 10 per nm. Each retains its complete set of minimum-hop copper targets. The 16 outcomes include the empty set. Bits from least to most significant denote Cu601 through Cu604.

#start("02   /   METHOD","A shared distribution and a worst pair")
For normalized target-set probabilities $p_s(T)$ at one position, use
$ C=sum_T min_s p_s(T), quad D=max_(s,t) 1/2 sum_T abs(p_s(T)-p_t(T)). $
The componentwise minimum is the largest measure dominated by every distribution. Every pair overlaps by at least C, so $D <= 1-C$. Equality holds for two scenarios. With three or more, different pairs may overlap on different sets. Adding scenarios can only reduce C and increase D, weakly. No cutoff for biological significance was introduced.

#tab((2fr,1fr,1fr,1fr),hd[Scenarios],hd[Count],hd[Mean C],hd[Mean D],
[Euclidean contact],[4],[0.91880],[0.08118],
[All weight controls],[13],[0.74971],[0.24945],
[Including offsets],[65],[0.58424],[0.41515])
#cap[Table 1. Unweighted means over the identical 3,638 positions. No empty or unresolved positions were treated as agreements.]
Flat, spherical, sharp cone and rounded cone profiles use a 0.35 nm aperture. Include vertical and Euclidean gaps at contact and Euclidean clearance after 0.10 nm lift, plus one shared area-only comparator. Repeat the 13 conditions at the center and four axial offsets of 0.10 nm. Exclude 233 of 3,871 resolved centers missing at least one neighbor. This samples displacement sensitivity, without estimating scanner error.

== Separate orientation control
The 11G control uses the single highest amino-acid atom in the disk. Across two Met468 conformers, three cutoffs (3.9, 4.0 and 4.1 Å) and five positions, 132 of 256 poses retained the same nearest set. None of the 30 settings retained one set across all orientations. The poses include the identity and 255 random rotations with seed 116. This is a different entry definition and is analyzed separately. Gain and kinetic alternatives in 13J–K lack an experimental mapping to these positions. No current or preferred electronic path follows.

#start("03   /   REPRODUCIBILITY","A clean checkout requires the historical baseline")
== Independent checks
An independent reviewer maximized probability differences over all 128 events on seven active outcomes and counted shared mass on 64 integer levels. Seed 1401 generated five distributions at 23 positions. Tests also cover missing rows, invalid probabilities, repeated scenarios, permutation invariance and nonwrapping offsets. Another reviewer independently checked orientation counts. The implementation checks normalization within absolute tolerance 1e−12 and rejects partial missing rows.
== Preliminary failures and corrections
A source archive without Git history produced six failures and eleven errors in tests that read historical source at 3f54391. In a detached Git worktree at 3bb95c5 the standalone suite passed, but six integrated failures and four errors revealed two untracked synthetic CSV controls. Commit 9fda7cc includes those fixtures. Its clean worktree reproduced the summary byte for byte.
#tab((2fr,1fr,1fr,1fr),hd[Suite at 9fda7cc],hd[Passed],hd[Skipped],hd[Expected failures],
[Standalone],[639],[31],[3],
[Optional backend],[668],[0],[5])
#cap[Table 2. The local working tree contains additional private or untracked tests. These totals describe the tracked revision. QC-028 and QC-029 remain open.]
== Replay
Use the project Python environment in a full local checkout, with OpenBLAS set to one thread and a noninteractive Matplotlib backend. The five public-structure derivatives are pinned by SHA-256 in benchmarks/stability14_inputs.json. The benchmark starts from those arrays, without rebuilding their upstream acquisition models.
#raw("python -m benchmarks.stability14\npython -m pytest -q tests/test_stability14.py\npython -m pytest -q\npython -m benchmarks.report14",block:true)
The final step requires Typst Python bindings. Inspect results/task_14/summary.json and maps.npz. A complete checkout is needed for the historical suite. The optional kinetics backend is unnecessary for the structural calculation.
