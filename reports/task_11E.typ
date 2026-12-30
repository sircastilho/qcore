#include "style11.typ"
#set document(title:"Q-CoRe | When structural routes change")
#tag[TASK 11E   /   ROBUSTNESS OF TASKS 11 AND 12]
= How stable are the two Lys408 routes?
#note[*Finding.* The two minimum-hop routes from Lys408 to Cu601 coexist as the only shortest routes over a cutoff interval about 0.085 Å wide. Its limits follow from the deposited coordinates. They do not specify a physical range for electron transfer.]
== Contact model
For chain A of public bilirubin oxidase 6IQZ (PDB v2.2), use default residue conformers, standard amino acids and metals (4,257 sites, 539 nodes). Connect two different nodes if their closest heavy atoms are within the inclusive cutoff $r$. Nonbonded contacts qualify. Compare against retaining deposited connections regardless of distance. Both edge sets agree at all eight sampled cutoffs for this selection.
$ d_(u v) = min_(i in u, j in v) norm(x_i - x_j), quad r_* = min_(P) max_(e in P) d_e $
The first connected path appears at 2.053804 Å via His462 ND1 to Cu601. Its 14 steps need not minimize length. Breadth-first traversal counts every path with the fewest edges. As the cutoff increases, the minimum hop count cannot increase. While it stays fixed, existing shortest paths persist. Binary search over sorted edge distances therefore locates changes in multiplicity.
#tab((1fr,1fr,1fr,1fr,2fr),hd[Cutoff / Å],hd[Edges],hd[Hops],hd[Routes],hd[Shared intermediates],
[3.0],[865],[7],[1],[All six],
[3.5],[1,463],[6],[5],[Phe407],
[3.9],[2,145],[5],[7],[Phe407],
[4.0],[2,286],[4],[2],[His398, Val432],
[4.1],[2,409],[4],[3],[His398, Val432],
[4.5],[2,719],[4],[5],[None],
[5.0],[3,096],[4],[10],[None],
[6.0],[3,908],[3],[1],[Ile400, Phe407])
== Which atoms change the outcome?
At 3.901307 Å, Phe407 CZ approaches Val432 N closely enough for the first four-step route. At 3.942362 Å the Val409–Val432 CG2 pair adds a second. At 4.027152 Å the Val432–Val442 CG1 pair adds a third. Thresholds shown are rounded. The second threshold is inclusive and the third exclusive for exactly two routes.
#cap[An independent raw PDB reader compared all integer coordinate pairs at 0.001 Å resolution. Edge counts, hop counts and multiplicities agree at 3, 3.5, 4, 4.5, 5 and 6 Å. The first connection agrees within 0.0000000000001 Å. This checks arithmetic on reported coordinates, not coordinate accuracy.]

#start("11   /   CALIBRATION","When incorrect labels pass the fit")
The synthetic five-site polygon from 11C is rotated 30° around x then 37° around z. Mask columns 0–23 and threshold the noisy silhouette at 0.5 (Gaussian SD 0.32, seed 11481). Each bank contains identity plus 1,023 random rotations with seeds 11–13. At each pixel translation require positive overlap and at least half the footprint visible. Rank by foreground intersection over union within the observed region.
#image("figures/task_11E/badlabels.pdf",width:100%)
#cap[*Figure 1.* Synthetic noisy crop. Points indicate winners, lines span eligible poses within 0.05 of peak overlap score and crosses mark empty searches. The three positions per condition correspond to banks 11–13. Probe position is withheld from fitting.]
== Two different errors
Four simulated reference positions have independent Gaussian noise of 0.02 nm per axis (seed 171). A pose must satisfy a two-dimensional RMS residual of at most 0.20 nm. Direct residuals were checked against the translation decomposition to within 0.000000000001 nm.
#tab((1.4fr,1fr,1.5fr),hd[Condition],hd[Eligible banks],hd[Winner probe error],
[Unconstrained],[3 of 3],[0.403–0.430 nm],
[Correct labels],[3 of 3],[0.023–0.164 nm],
[All x shifted +0.30 nm],[3 of 3],[0.196–0.272 nm],
[One swapped pair],[0 of 18],[No winner])
A common offset can be absorbed by shifting the projected molecule. For residuals $p_i + t - y_i$, changing both $t$ and every $y_i$ by the same vector leaves all residuals unchanged. The image score can still change. The biased case increased probe error in every bank. Six pair swaps tested separately across the three banks left no eligible pose.
#note[*Practical limit.* Keep a separately calibrated check point outside the fit. A successful residual test alone cannot certify absolute position. Empty searches refer to the sampled banks and gates only.]

#start("12   /   ENTRY AND CONFORMATION","The starting residue matters")
In 11D, twelve fixed starts kept their minimum-hop route sets under 20 single-residue conformer switches. Here we expand the entry search. On the unchanged PDB xy plane use a 0.1 nm grid enclosing default coordinates with a 0.5 nm margin after outward rounding. At each of 5,600 centers choose the highest z amino-acid atom within a disk, breaking ties by source order. This synthetic probe does not establish an STM pose.
#image("figures/task_11E/joint.pdf",width:100%)
#cap[*Figure 2.* Changes across 112,000 dependent disk–switch pairs per radius. Default occupancies were 2,898 and 3,461 disks. Atom-row changes include gained or lost entries. Residue, hop and route comparisons require both entries. Fixed-start controls reuse the baseline residue even if the projected atom changes.]
== Separating two causes
At 4 Å compare all shortest routes to Cu601 by recursively matching each unique node label and the sorted successor subtrees one hop closer to the target. SciPy distances and counts were checked against sampled production results. Direct projection norms checked a subset of disk selections.
For 0.15 and 0.35 nm radii, 23 and 48 pairs switched entry residues. Recomputing entry changed route sets in 239 and 327 pairs. Even holding entry fixed, 216 and 279 pairs changed. The Met468 switch accounted for 176 and 227 fixed-start changes. Overlapping disks repeatedly sample the same residue. These counts cannot estimate populations or identify an electronic mechanism.
== Reproduction and review
From the checkout use the project Python environment. Run each module with the prefix #raw("python -m benchmarks.") in this order: #raw("oracle11e"), #raw("cutoff11e"), #raw("badlabels11e"), #raw("joint11e"), #raw("report11e") (Typst binding). JSON and logs are in #raw("results/task_11E"). Run #raw("python -m pytest -q").
#note[*Technical review.* Standalone 500 passed, 17 optional skips. Integrated 517 passed. Both retain three historical expected failures. The cutoff oracle was developed separately. Projection checks share benchmark code. No production defaults changed. Electronic weighting remains pending.]
