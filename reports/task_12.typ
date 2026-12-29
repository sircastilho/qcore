#include "style11.typ"
#set document(title:"Q-CoRe | Residue networks and competing structural paths")
#tag[TASK 12    /    Q-CoRe     •     KonoLab]
= Which residues connect a region to copper?
We built an undirected graph to compare structurally plausible connections between a projected region and a selected metal. The output describes minimum contact counts, alternative paths and their dependence on the pose and contact definition. All demonstrations use a constructed silhouette or public coordinates. There are no experimental channel assignments.
== Vertices, edges and evidence
Each nonmetal residue is one vertex keyed by source, selected model, author and label namespaces, chain, component, hetero identity, sequence and insertion. Each metal atom is a distinct vertex even inside a cofactor. Preserve every selected atom index for reconstruction. Water can be excluded. Atoms in one residue are treated as internally connected at no cost. This approximation discards the internal length and direction of a route.

An edge requires a positive inter-node distance at or below the global cutoff between sites other than H, D and T, or a resolved deposited connection. Retain deposited connections even beyond the cutoff, flag unresolved records separately and retain the closest witness pair for each geometric category. Unknown elements may contribute generic contacts.
#tab((1.1fr,2fr),hd[Geometric tag],hd[Additional screen within the global cutoff],
[Peptide candidate],[Same-chain polymer C and N sites at 1.1–1.6 Å],
[Disulfide candidate],[Cys SG pair at 1.8–2.3 Å],
[Polar candidate],[N or O sites at 2.4–3.5 Å],
[Aromatic contact],[Two listed ring atoms in Phe, Tyr, Trp or His],
[Metal donor candidate],[Deposited metal element and configured pair cutoff],
[Water context],[At least one water vertex on the edge])
#cap[*Table 1.* Screens may overlap. Polar proximity lacks donor protonation and hydrogen angles. Aromatic proximity lacks ring orientation. A contact tag alone establishes neither a bond nor an electron-transfer step.]
== Paths and sensitivity
The search enumerates distinct loopless paths using a shortest-path search followed by spur deviations. Rank by edge count then canonical node order. For each internal vertex in the returned paths, repeat the minimum-hop search with that vertex excluded. A disconnected result is recorded explicitly. This is a graph perturbation, not a simulated mutation.

#start("12    /    STRUCTURAL RESULTS","The same disk can select different residues")
#image("figures/task_12/routes.pdf",width:100%)
#cap[*Figure 1.* A, start residues across 54 retained poses, counted once per pose. B, number of distinct minimum-hop routes from Lys408 to Cu601 with and without water. The two controls in B also include nonprotein components absent from A.]
The source was the highest standard amino-acid atom centre within 0.35 nm of the synthetic map centre, looking from positive z. A pose without a hit remains unassigned. The same disk yielded 12 source residues across eight rotations and their alternative translations. Lys408 appeared for 19 poses, His262 for 10 and Asn193 for seven. The minimum distance to Cu601 ranged from three to seven hops. Counts depend on the sampling procedure.

For the exact geometric match, the 4 Å protein-and-metal graph contained 539 vertices and 2,286 edges. The two shortest paths from Lys408 were
#note[*Lys408 → Phe407 → Val432 → His398 → Cu601* \ *Lys408 → Val409 → Val432 → His398 → Cu601*]
The first path has minimum inter-node distances of 1.325, 3.901, 3.643 and 2.065 Å. The first edge matches the peptide screen. The two central edges are generic contacts. The last has deposited coordination support. Removing either Val432 or His398 increased the shortest length from four to five. Removing Phe407 or Val409 alone left a four-hop alternative.
== Dependence on the global cutoff
At 3.5 Å, all five shortest routes used Phe407 and required six hops. At 4 Å, both shortest routes used Val432 and His398. At 4.5 Å, five four-hop routes shared no internal vertex across the full set. No single residue is obligatory across these settings. Adding water changed the edge counts substantially but left minimum lengths and counts unchanged in these comparisons.

#start("12    /    VALIDATION","Separating recurrence from necessity")
Let $d_s(v)$ and $d_t(v)$ be unweighted distances from the source and target. Let $n_s(v)$ and $n_t(v)$ count shortest paths from each endpoint. Breadth-first traversal accumulates each count from the preceding distance layer. For a reachable target, an internal vertex lies on a shortest route exactly when
$ d_s(v) + d_t(v) = d_s(t) . $
Under that condition the number of shortest routes through it is $n_s(v)n_t(v)$. Equality with $n_s(t)$ makes it obligatory for the current minimum. The count is independent of how many example paths are displayed. Keeping only five examples can hide alternatives. For example, the Asn335 start yielded 57 shortest paths.

#tab((1fr,1fr,1fr,1fr,1fr),hd[Cutoff Å],hd[Water],hd[Edges],hd[Hops],hd[Paths],
[3.5],[No],[1,477],[6],[5],[4.0],[No],[2,308],[4],[2],[4.5],[No],[2,747],[4],[5],
[3.5],[Yes],[2,701],[6],[5],[4.0],[Yes],[4,323],[4],[2],[4.5],[Yes],[5,455],[4],[5])
#cap[*Table 2.* Fixed endpoints Lys408 and Cu601. The model contains 4,858 selected sites before water filtering, 545 vertices without water and 1,081 with water. Other components remain in both controls. Do not compare edge counts directly with the 539-vertex protein-and-metal selection.]
== Independent checks
Exhaustive enumeration on 24 seeded seven-node graphs checked route order, exclusions and counts. Dense distance blocks verified all screened edges independently of the KD tree. SciPy shortest paths verified lengths after vertex removal. Matrix powers checked minimum path counts because any walk attaining the minimum must be simple. A synthetic 7 Å annotated pair survived a 0.1 Å cutoff.
#note[*Technical decision* \ Accept for structural screening. The results do not identify a preferred electronic path. Equal edge costs omit covalent lengths within a residue, tunnelling decay, solvent dynamics, contact energetics and reorganization. The next scientific decision is how to validate and parameterize electronic weights against an independent reference.]
#pagebreak()
#include "replay11.typ"
