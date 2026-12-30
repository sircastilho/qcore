#include "style11.typ"
#set document(title:"Q-CoRe | Structural alternatives in 6IQZ")
#tag[TASK 11F   /   STRUCTURAL ROUTES AND ORIENTATION]
= Which contact explains the Met468 effect?
#note[*Result at 4 Å.* Removing the Met468–Ala108 contact alone reproduces the complete shortest-route sets of the alternate structure for all 535 amino-acid starts. Adding the Met468–Glu463 contact alone leaves every baseline set unchanged.]
== Structural comparison
Public bilirubin oxidase 6IQZ v2.2, chain A, supplies 535 standard residues and four individual copper nodes. Hold the selected model and all other conformers fixed. Switch Met468 from A to B (reported occupancies 0.75 and 0.25). Use the minimum positive inter-node heavy-atom distance, admitting nonbonded neighbors at or below the cutoff. Deposited-only edges are excluded from the sensitivity sweep. Cu601 is the fixed destination. No electronic role is assigned.
#image("figures/task_11F/met.pdf",width:96%)
#cap[*Figure 1.* Each bar counts distinct fixed starts. Changes to the complete minimum-hop route set include changes at constant hop count. The 3 Å comparison only tests the sampled graph. The x axis is categorical.]
At 4 Å, 12 atom pairs leave the contact list and 13 enter. Only two residue adjacencies change. Met468 CE to Ala108 CB increases from 3.631 to 4.451 Å. Met468 CG to Glu463 O reaches 3.338 Å in B. Direct atom distances check the neighbors. Artificial graphs with only one adjacency changed isolate each contribution. They do not represent physical structures.
== Route consequences
For each node, recursively compare its label and all successors one hop closer to Cu601. This represents every shortest path. Of 535 starts, 69 change route sets and eight change hop count. Leu493 goes from one six-hop route to 52 seven-hop routes. Gln514 keeps nine hops while multiplicity falls from 480 to 426. Lys408 retains both four-hop routes. The effect depends on where the measurement starts.

#start("02   /   CONTACT SCALE","Which route sets persist?")
For a cutoff $r$, write $h(r)$ for minimum hops and $n(r)$ for the number of such routes. Increasing $r$ only adds edges. Thus $h$ cannot increase. While $h$ stays fixed, every previous shortest path remains shortest. Equal pairs $(h,n)$ at the endpoints certify an unchanged shortest-path set throughout the interval.
#image("figures/task_11F/persistence.pdf",width:100%)
#cap[*Figure 2.* Default conformers. Twelve fixed entries to Cu601. The top panel shows hop count, the lower panel the base-ten logarithm of path count. White dashes locate 4 Å. The two color scales differ. Narrow intervals may be smaller than a printed pixel.]
== Exact transitions on represented coordinates
Recursively bisect 1,635 distinct tested radii including the endpoints, skipping certified constant ranges. Start each interval at the activating distance and exclude its right endpoint except at the end of the scan. The results file retains every interval and obligatory intermediate. Six direct checks per start and a separate exhaustive synthetic sweep test the procedure.
#tab((1fr,1fr,1fr,1fr,1fr),hd[Entry],hd[Hops],hd[Routes],hd[Lower / Å],hd[Upper / Å],
[Asn335],[7],[57],[3.988533],[4.004546],
[Lys408],[4],[2],[3.942362],[4.027152],
[Pro423],[4],[1],[3.855962],[4.675527],
[Ala369],[3],[2],[3.500000],[5.000000])
#cap[*Table 1.* Intervals containing 4 Å. Limits are rounded. Ala369 spans the full scan. Width is a measure of sensitivity to a numerical threshold, independent of the number of physical realizations.]

#start("03   /   SURFACE CONTROLS","How a plane changes the entry")
Use a flat geometric proxy for graphene. Center the selected sites laterally and shift the lowest site to zero height. Use identity and 255 SciPy random rotations (seed 116). The uppermost amino-acid atom in a central 0.35 nm disk defines entry. All 256 poses have an entry. The rigid contact graph stays fixed at 4 Å. Only the selected start and the preference score depend on orientation.
$ S = sum_i (A_i / sum_j A_j) exp(-z_i / lambda) (H h_i - Q q_i), quad lambda = 0.5 "nm" $
Estimate exposed area $A_i$ with 128 sphere samples per atom and a 0.14 nm probe added to Bio.PDB radii. Assign a binary hydrophobic label to side-chain carbon and sulfur sites in Ala, Val, Ile, Leu, Met, Phe, Trp and Pro. Label Lys NZ and Arg NH1/NH2 positive, Asp OD1/OD2 and Glu OE1/OE2 negative. Other charge labels are zero. These are dimensionless indicators.
#image("figures/task_11F/pose.pdf",width:100%)
#cap[*Figure 3.* Dot area gives the fraction within each group. Compare the whole bank with the top 16 scores per scenario. Groups can overlap. They have no probability interpretation.]
#tab((1.5fr,1fr,1fr,1fr,1fr),hd[Scenario],hd[H, Q],hd[Entries],hd[Hops],hd[Top entry],
[All poses],[0, 0],[158],[2–9],[Unranked],
[Hydrophobic],[1, 0],[10],[3–8],[Val331],
[Negative],[0, −1],[9],[5–7],[Gln22],
[Positive],[0, +1],[12],[4–8],[Ala243],
[Mixed],[1, −1],[11],[6–8],[Pro158])
#cap[*Table 2.* Entries are distinct upper residues. The bottom interface controls ranking. The top probe samples the opposite side. No experimental image, explicit graphene lattice, adsorption energy or protonation calculation enters this test.]

#start("04   /   REDUNDANCY AND REVIEW","Can other routes bypass shared residues?")
At 4 Å the two shortest Lys408 routes share His398 and Val432. Excluding both nodes still permits five routes of five hops. One passes through Phe407, Asp430, Ile400 and Cys457 before Cu601. Removing only His398 leaves 15 minimum routes of five hops. Removing only Val432 leaves eight of five hops. Met468 alone leaves the original shortest pair unchanged.
#tab((1fr,1fr,1fr,1fr),hd[Cutoff / Å],hd[Hops],hd[Shortest routes],hd[Disjoint routes],
[3.5],[6],[5],[4],
[4.0],[4],[2],[6],
[4.5],[4],[5],[6])
#cap[*Table 3.* Disjoint routes may use more steps. They share endpoints but no internal nodes. Graph deletion tests connectivity only and do not simulate molecular mutations.]
== Independent verification
A separate PDB reader selected conformers by occupancy, compared integer squared distances in thousandths of an Å and counted shortest paths by breadth-first search. Split each internal node into input and output with unit capacity. Give contact arcs capacity above any possible internal cut. Maximum flow produces disjoint paths. A vertex cut of the same size certifies optimality.
At 4 Å one such cut comprises Asn459, Cys457, His398, His462, Met467 and Thr397. Restoring any one reconnects the endpoints. The production graph agrees on every edge at all three radii and on hop counts and multiplicities for the baseline and all 45 single and paired exclusions among His398, Val432, Phe407, Val409 and Met468. Every one of these exclusions retained connectivity.
== Reproduce from the project environment
Run each module with the prefix #raw("python -m benchmarks.") followed by #raw("met11f"), #raw("ablation11f"), #raw("persistence11f"), #raw("pose11f"), #raw("redundancy11f") and #raw("report11f") separately. The last needs the Typst binding. JSON and logs are in #raw("results/task_11F"). Run #raw("python -m pytest -q").
#note[*Internal review.* Standalone 502 passed and 17 optional checks skipped. Integrated 519 passed. Three historical expected failures remain in both. The structural and projection checks share some production routines. Only the redundancy oracle reads coordinates independently. No production defaults changed. Electronic weighting and experimental interpretation remain pending.]
