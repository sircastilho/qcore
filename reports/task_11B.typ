#include "style11.typ"
#set document(title:"Q-CoRe | Independent audit of orientation and structural routes")
#tag[TASKS 11 + 12   /   FOLLOW-UP AUDIT]
= Opening and validating Q-CoRe
*Local decision.* The public synthetic workflow now runs from a shell with the isolated environment. Its outputs support structural sensitivity studies. The geometry cannot establish molecular orientation in an experiment. No electronic weights were introduced.
== Launch and reproduction
The default interpreter failed to import Bio in the primary launcher and in the workflow. The local runner locates an existing compatible Python environment without changing system packages. Run from the project root with a new directory name.
#block(fill:sand,inset:10pt,width:100%)[#raw("./qcore demo audit-example\n./qcore orient --help\n./qcore channels --help")]
The example writes poses.json, graph.json and summary.txt. The primary and Studio menus both passed start and exit tests. The new commands remain separate from the interactive menu. Invoking the scripts with an unconfigured system interpreter still fails. The previous GitHub snapshot lacks these local modules.
== Confirmed defects and independent checks
*Thresholds.* For a sample equal to one, the next binary64 value above one previously narrowed to one for half and single precision images. Preserve threshold precision and compare wide integer samples with the integer ceiling. A physical centre must also round-trip to its row and column. A 1 nm pitch at a numerically unresolved origin of 10¹⁸ nm now fails explicitly.

*Contacts.* Two unbonded sites separated by (1,1,1) Å disappeared at the exact reported cutoff $sqrt(3)$ Å due to the squared search radius. A cube now retrieves candidates before the Euclidean distance check $0 < d <= r$. Tests include the adjacent representable cutoffs. Reject shared and alternate duplicates of one selected atom site before building edges.

*Pose batches.* A disk that landed on the target itself used to abort the entire batch. The regression with source row 7135 as target retains all 54 poses, marking 19 as already at target and searching 11 other distinct starts. A missing entry and disconnected endpoints are separate outcomes.
#note[Before this audit the integrated suite had 475 passes. It now has 486. The standalone run had 469 passes and 17 optional skips. Both retained three expected historical Alpha failures. All five archived numerical comparisons matched after correction.]

#start("11B   /   STRUCTURAL ROBUSTNESS","Which residues remain necessary?")
The synthetic 6IQZ control uses deposited coordinates of standard amino acids and metal ions, first model, coherent alternate selection, no waters. The 101 × 101 silhouette at 0.10 nm pitch yielded 54 poses across eight rotations (128 samples, seed 11, absolute overlap tolerance 0.10). The uppermost amino-acid centre in a disk of radius 0.35 nm at the map origin gives 12 different starts. Each start receives equal weight here.
== Sensitivity across 252 graphs and endpoint choices
For each start we traced all minimum-hop paths to Cu601 at 21 cutoffs from 3.50 to 4.50 Å in steps of 0.05 Å. Resolved deposited connections remain eligible independently of distance. Three directly rebuilt edge sets agreed with the sweep. A vertex is obligatory if the number of shortest paths through it equals the total count. Counts do not depend on how many example paths are printed.
#tab((1.6fr,1fr,1fr),hd[Obligatory intermediate],hd[Lys408 only],hd[All starts],
[His398],[16 / 21],[69 / 252],
[Val432],[10 / 21],[44 / 252],
[Phe407],[9 / 21],[22 / 252],
[None],[2 / 21],[77 / 252])
#cap[*Table 1.* All endpoints were connected. Rows can overlap because several internal vertices can be obligatory at once. Frequencies describe a parameter grid, not measured probabilities.]
For Lys408, both Val432 and His398 were obligatory at every sampled point from 3.95 through 4.40 Å. At 4.45 and 4.50 Å no internal residue was obligatory. The two shortest routes at 4.00 Å pass through Phe407 or Val409 before converging on Val432 and His398. Generic spatial contacts are permitted without covalent connectivity. No residue is obligatory in all 252 comparisons.
== Reproduction record
With Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1 and Biopython 1.89 run the following modules in order using Python in the project environment.
#block(fill:sand,inset:9pt,width:100%)[#raw("python -m benchmarks.validation11\npython -m benchmarks.blind11\npython -m benchmarks.public12\npython -m benchmarks.robustness12\npython -m pytest -q")]
#cap[Public PDB 6IQZ revision 2.2. SHA-256 \ #raw("bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a")]
