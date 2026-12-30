#include "style11.typ"
#set document(title:"Q-CoRe | Four copper targets in 6IQZ")
#tag[TASK 11G   /   SYNTHETIC STRUCTURAL MAPS]
= Can hop count distinguish the four coppers?
#note[*Only 1,075 of 3,460 occupied probe positions have a unique minimum.* At the central position Lys408 is four hops from every copper. It has 2, 2, 2 and 4 shortest paths to Cu601 through Cu604 respectively. Counting more paths does not establish greater conductance.]
#image("figures/task_11G/maps.pdf",width:100%)
#cap[*Figure 1.* Deposited frame, 4 Å cutoff. The four distance maps share the first scale. The lower middle panel marks unique minima by target and all ties in charcoal. The right panel counts targets whose shortest-path multiplicity changes when transit through other copper sites is forbidden. Gray background has no amino-acid entry.]
== Reading the map
Public 6IQZ v2.2, chain A, contains bilirubin oxidase. Select 535 standard amino acids and four individual copper sites, 4,257 atoms in total, using default residue conformers. Subtract the selected centroid without rotating. At each point of an 81 × 81 grid from −4 to 4 nm with spacing 0.1 nm, take the highest amino-acid atom inside a closed disk of radius 0.35 nm. Source order resolves exact height ties. Of 6,561 positions, 3,101 have no entry and the rest sample 154 different residues.
Nodes are residues or individual copper sites. A positive heavy-atom separation at most 4 Å supplies an undirected contact, including nonbonded contacts. Count minimum edges from the entry residue to each target. No experimental STM data enter these maps. Hop count has no units of distance, time or current.

#start("02   /   PROBE POSITION","How far can the probe move?")
For entry $s$, let $h_t(s)$ denote minimum hops to target $t$. Preserve the entire set $W(s) = {t : h_t(s) = min_j h_j(s)}$. Compare positions separated along x or y once per unordered pair. Separate pairs gaining or losing an entry. Never count two absent entries as agreement.
#image("figures/task_11G/shifts.pdf",width:100%)
#cap[*Figure 2.* Number of cardinal directions changing the set of minimum-hop targets at each offset. Only centers with all four neighbors occupied are colored. The table below also includes valid pairs at the periphery.]
#tab((1fr,1fr,1fr,1fr,1fr,1fr),hd[Step / nm],hd[Gain or loss],hd[Both valid],hd[Entry changed],hd[Hop vector changed],hd[Set changed],
[0.1],[336],[6,752],[1,635],[1,207],[639],
[0.2],[666],[6,587],[2,853],[2,122],[1,161],
[0.3],[960],[6,437],[3,806],[2,850],[1,609],
[0.5],[1,492],[6,154],[5,004],[3,860],[2,357])
#cap[*Table 1.* Entry changes compare residue labels. Hop vector changes require at least one target distance to change. Overlapping disks and repeated residues make these dependent comparisons.]
== Other copper sites as intermediates
#tab((1fr,1fr,1fr,1fr,1fr),hd[Target],hd[Occupancy],hd[Sole minimum],hd[Including ties],hd[Fewer paths],
[Cu601],[0.93],[833],[1,672],[0],
[Cu602],[0.76],[170],[2,091],[8],
[Cu603],[0.43],[72],[1,468],[1,019],
[Cu604],[0.15],[0],[2,263],[151])
#cap[*Table 2.* Occupancy is deposited metadata. Remaining columns count probe positions. Removing the other coppers for each target preserved every minimum hop distance but sometimes reduced path counts. The four-site model assumes all deposited positions for screening, without inferring joint occupancy or redox states.]

#start("03   /   JOINT SENSITIVITY","Changing the view and the contact rule")
Cross 256 rigid poses (identity plus 255 SciPy rotations, seed 116), Met468 alternatives A and B, three cutoffs (3.9, 4.0, 4.1 Å), and five probe locations (center and four axial shifts of 0.1 nm). Keep the default centroid and allow other copper intermediates. All 7,680 cases had an entry. In 4,588 cases at least two coppers shared the minimum. Sole minima for Cu601 through Cu604 numbered 1,612, 1,038, 442 and zero.
#image("figures/task_11G/factor.pdf",width:100%)
#cap[*Figure 3.* Fraction of paired comparisons changing the minimum-hop target set. Each preference group retains the same 16 baseline poses under every perturbation. Groups may overlap. No change in this set was observed for Met468 alone.]
#tab((2fr,1fr,1fr,1fr),hd[Paired comparison],hd[Pairs],hd[Hop vector changed],hd[Set changed],
[Shift versus center],[6,144],[1,031],[546],
[Met468 B versus A],[3,840],[138],[0],
[3.9 or 4.1 versus 4 Å],[5,120],[1,240],[848])
== Geometry and surface preferences
For the lower plane, reuse the 11F score $sum_i (A_i / sum_j A_j) exp(-z_i / lambda) (H h_i - Q q_i)$ with $lambda = 0.5$ nm. Heights are relative to the lowest site. Exposed area uses 128 directions and a 0.14 nm probe. Binary hydrophobic side-chain and signed Lys/Arg versus Asp/Glu labels represent preferences. Compare all poses with the highest 16 for each pair of weights $(H,Q)$ equal to (1,0), (0,−1), (0,1) or (1,−1).
Changing cutoff altered the minimum set in 112 of 320 comparisons in the negative group and 30 of 320 in the positive group. This contrast describes selection of different poses. It does not estimate a charge effect on electron transfer, an adsorption energy or an experimental probability.

#start("04   /   VERIFICATION","Independent checks and limits")
== Calculation and reference
For a fixed target, compute unweighted graph distances with SciPy. Set the target count to one. In order of increasing distance sum counts of neighbors one hop closer. This counts every shortest route once. Repeat after excluding other copper nodes. Since a route passing through a different copper reaches that site first, the global minimum set cannot depend on allowing further copper transit. Individual target distances could change in other graphs.
An independent implementation reads PDB columns directly, selects the highest reported residue occupancy with alphabetical tie breaking, and uses integer coordinates in thousandths of an Å. Multiply the centered projection by 4,257 to retain the exact centroid. Compare squared lateral distances to the squared scaled disk radius. Breadth-first traversal independently counts shortest routes.
#note[*Agreement.* Every entry label and empty position agreed. All 535 × 4 × 2 target comparisons matched in hop count and multiplicity. Across distinct starts, forbidding copper transit changed 1, 4, 189 and 72 path counts respectively. Repeated map positions explain the different totals in Table 2.]
== Reproduction
Input SHA-256 for the public 6IQZ PDB file: #linebreak()
#text(size:9pt)[#raw("bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a")]
Run from the checkout with the project Python environment and the Typst binding for the last step.
```
python -m benchmarks.pose11f
python -m benchmarks.oracle11g
python -m benchmarks.maps11g
python -m benchmarks.factor11g
python -m pytest -q
python -m benchmarks.report11g
```
Outputs are under results/task_11G and figures/task_11G. The initial JSON writer rejected a NumPy integer. Explicit conversion to native integers preserved the calculations. The preliminary log remains available. Standalone testing passed 504 with 17 optional skips. Integrated testing passed 521. Three historical expected failures remain in each run.
== Decision
Internal review supports structural exploration. The joint screen shares production inputs and sampled route checks. Independent full verification covers the identity map. No production defaults changed. Test projection shape and tip response before comparing against calibrated data. Electronic weighting remains pending.
