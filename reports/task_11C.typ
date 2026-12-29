#include "style11.typ"
#set document(title:"Q-CoRe | Cropped projections and contact evidence")
#tag[TASK 11C   /   CONTINUED VALIDATION OF TASKS 11 AND 12]
= How a partial image can fit the wrong pose
A synthetic crop removed 101 of 289 positive pixels. A different molecular projection then matched the remaining silhouette with 0.938 intersection over union (IoU), despite a rotation error near 89°. This failure affected all three starts. Even the closest retained rotation was 65.96° from the truth.
#image("figures/task_11C/stress.pdf",width:100%)
#cap[*Figure 1.* Angular and hidden-site errors across random seeds 11, 12 and 13, left to right in each condition. Orange dots mark winning poses. Teal lines span alternatives within 0.05 of peak IoU. The black-box test withholds the true rotation from each bank. No experimental height or current is used.]
== Independent control
Five noncoplanar sites define a polygon after rotation by 30° around x and then 37° around z. Direct side tests generate the silhouette at (row 20, column 27) on a 46 × 53 array. Steps point left by 0.11 nm per row and up by 0.08 nm per column. The artificial probe offset from the centroid is (0.18, −0.12, 0.35) nm. The probe error includes translation. The angle uses the trace of the relative rotation.
$ theta=arccos((upright("tr")(R_"fit" R_"true"^T)-1)/2), quad J=abs(M inter H)/abs(M union H) $
Each bank has 1,024 initial rotations followed by five local refinement scales. Threshold 0.5, Gaussian noise σ = 0.32 with seed 11481 and a region retaining columns 24 onwards (zero-based) give four paired conditions. On complete images with and without noise the winning errors were 1.74–5.12°. Noise plus cropping gave 99.54–106.92°. Reusing one noise realization limits generalization.
#note[*New safeguard.* Count foreground pixels touching a scan edge, a region boundary or invalid data by four-neighbour adjacency. Preserve the full model area in IoU. A warning prompts inspection. Isolated noise also triggered the warning. Absence of a warning cannot certify completeness.]

#start("12   /   CONTACT EVIDENCE","Do unbonded contacts change a route?")
We examined the public 6IQZ v2.2 bilirubin oxidase structure. The first model with automatic conformers and all components yielded 4,858 sites, 1,081 graph vertices and 4,323 edges at 4 Å. A residue pair can share several atom-level contacts. Counting each residue pair once hides this redundancy.
== What the annotation records
Among the edges, 2,117 had N/O pairs within 2.4–3.5 Å. Of these, 547 involved water with another nonwater polar neighbour. This is an edge count, not the number of bridging waters. Explicit hydrogen geometry requires a resolved intranode N/O to H, D or T record. None was reported here. Without that evidence we retain proximity only.

There were 190 edges with eligible side-chain C–C proximity and 59 with complete aromatic geometry. The carbon screen excludes backbone C and CA and uses Ala, Val, Ile, Leu, Met, Phe, Trp and Pro. Normals come from least-squares fits to the named ring atoms with one fused plane for Trp. The unsigned angle is the arccosine of the absolute dot product of unit normals. Neither criterion measures an interaction energy.
#note[*Counterexample.* The Trp396 CD1–His398 NE2 pair has a deposited LINK at 1.40 Å. Ring centres are 4.893 Å apart and the plane angle is 64.77°. Both evidence types are retained. Ring proximity cannot establish an exclusively noncovalent contact.]
== Two different ways to remove carbon contacts
The illustrative start Lys408 is selected by a disk in a synthetic projection. Two minimum-hop paths reach Cu601 via Phe407 or Val409, then Val432 and His398. For Phe407 and Val432, CE1–CB spans 3.969 Å and CZ–N spans 3.901 Å. For Val409 and Val432 only CG2–CG2 falls within 4 Å at 3.942 Å.
#tab((2fr,1fr,1fr),hd[Structural control],hd[Minimum hops],hd[Shortest routes],
[All edges],[4],[2],[Remove entire carbon-tagged edges¹],[5],[9],[Remove only eligible carbon pairs],[4],[1])
#cap[¹ Keep deposited connections, peptide and disulfide candidates and screened metal donors. In the pair-only control the Phe407–Val432 edge survives through CZ–N. These graph perturbations model neither residue mutations nor electronic tunnelling.]

#start("11C   /   ROBUSTNESS","What survives across 12 starting residues?")
The synthetic 6IQZ silhouette used 4,257 protein and metal sites, 0.10 nm pitch, seed 11 and 128 initial rotations including identity. A 0.10 IoU window retained 54 poses. Within a central 0.35 nm disk the uppermost amino-acid site identified 12 distinct starts. The route experiment uses those residue labels in the larger all-component graph. Each start contributes once. The target is always Cu601.
#tab((2fr,1fr,1fr,1fr),hd[Excluded evidence],hd[Edges left],hd[Longer],hd[Count changed],
[None],[4,323],[0],[0],[Polar edges¹],[2,585],[3],[9],[Ring edges¹],[4,265],[2],[3],
[Side-chain carbon edges¹],[4,149],[3],[6],[Water edges¹],[2,310],[0],[3],
[Carbon pairs only],[4,210],[0],[3],[All unprotected edges],[552],[12],[10])
#cap[*Table 2.* Longer counts starts whose minimum hop count increased. The last column counts changes in the number of shortest paths. All 12 remained connected in every control. ¹ Each removal is separate, with the protected categories defined on the preceding page. Protected water contacts can remain.]
== Validation and reproduction
Independent dense distances and covariance-based plane normals cross-checked the annotations. Synthetic tests include incomplete rings, explicit hydrogen triplets, missing connectivity and reordered input. Initial tests exposed missing visibility diagnostics. One malformed fixture assigned two residue identities to the same site. The corrected fixture uses two distinct aromatic residues. The original logs remain available.
#block(fill:sand,inset:9pt,width:100%)[#raw("python -m benchmarks.stress11c\npython -m benchmarks.contact11c\npython -m pytest -q\n./qcore channels benchmarks/structures/6IQZ/6IQZ.pdb graph.json --contacts")]
#cap[Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1, Biopython 1.89. Public PDB SHA-256 \ #raw("bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a")]
The integrated suite passed 499 tests. Standalone passed 482 and skipped 17 optional tests. Both retain three expected historical Alpha failures.
*Decision.* Retain alternative poses, review boundary warnings and compare atom-level evidence before proposing structural channels. The next validation requires independently constrained orientations and complete calibrated fields. No preferred electronic route or transfer rate has been established.
