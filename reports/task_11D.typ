#include "style11.typ"
#set document(title:"Q-CoRe | Partial observations and atomic continuity")
#tag[TASK 11D   /   ORIENTATION AND STRUCTURAL ROUTES]
= Can landmarks constrain a cropped view?
For a projected footprint $H$, valid observed region $O$ and foreground $M subset.eq O$, the partial score ignores unobserved pixels. The full comparator counts all footprint pixels in the union. We require positive overlap and at least half of the footprint visible.
$ J_"visible" = abs(M inter H) / abs(M union (H inter O)), quad c = abs(H inter O) / abs(H) $
#image("figures/task_11D/landmarks.pdf",width:97%)
#cap[*Figure 1.* Synthetic five-site silhouette. Points show winners and lines span near ties within 0.05 of the best eligible score. The probe is withheld. Errors include rotation for the angle and both translation and rotation for the probe.]
== What the extra information buys
The 11C polygon is rotated 30° around x then 37° around z. We exclude columns 0–23 and threshold at 0.5. Each bank contains identity and 1,023 random rotations (seeds 11–13), without refinement or the true rotation. Pixel translations use calibrated axes. Four labelled full-field projections have Gaussian noise of 0.02 nm per axis (seed 171). We accept a root mean squared two-dimensional error of at most 0.20 nm across these sites.
#tab((1fr,1fr,1fr),hd[Noisy crop],hd[Angle error],hd[Probe error],
[Full],[43.52–88.83°],[0.086–0.571 nm],
[Visible],[156.42–166.21°],[0.403–0.430 nm],
[Visible + labels],[9.78–40.60°],[0.023–0.164 nm])
#note[*Interpretation.* Winner ranges across three banks show substantial residual uncertainty. Even the clean visible-only winners span 9.78–168.75°. Labels simulate external information. A crop cannot independently supply them. No experimental registration is established.]

#start("12   /   CONTINUITY","What is hidden inside one graph step?")
A residue graph can enter and leave an amino acid through different atoms. Fixing the contact witnesses makes that internal separation measurable. We retain unbonded inter-residue proximity contacts. The residue search order is unchanged.
== Fixed endpoints in public 6IQZ
We use the first model of PDB 6IQZ v2.2, default residue conformers, standard amino acids and metals. A 4 Å proximity graph links sites in different nodes. The synthetic identity view selects Lys408 NZ (source row 7135). The destination is Cu601 (9342), chain A. Both minimum-hop routes go through Val432 and His398 after the indicated first intermediate.
$ L = sum_i d_i^"internal" + sum_j d_j^"contact" $
Each contact uses the stored closest atom pair. Within each standard residue we minimize summed Euclidean lengths between entry and exit along an atom-name template with element checks. Identical sites contribute zero. Missing connections, ambiguous names on a required traversal or unsupported internal chemistry leave the total unresolved.
#tab((1.35fr,1fr,1fr,1fr),hd[First intermediate],hd[Internal / Å],hd[Contact / Å],hd[Total / Å],
[Phe407],[29.1468],[10.9340],[40.0808],
[Val409],[26.6236],[10.9792],[37.6027])
#cap[*Table 2.* Four contacts per route. The internal contribution differs by 2.52 Å while the summed contacts differ by under 0.05 Å. Totals use unrounded values.]
== Separate calculation
For five route examples an independent calculation recomputed closest pairs from dense distance matrices and constructed intra-residue edges at 1.10–1.85 Å. Floyd–Warshall distances agreed with the template calculation within 0.000000001 Å for this fixture. This distance window is a limited check on these heavy atoms. It cannot establish general connectivity.
#note[*Scope.* Omitting a terminal atom measures a different segment. Keep terminal rows fixed when comparing paths. Choosing each closest pair independently need not minimize the entire path. Length alone cannot establish coupling, rate or a preferred conduction channel.]
== Preliminary test failure
An artificial proline ring put both arcs on one line, producing a tie. Bending the competing arc made the intended strict ordering testable without changing the expected direct distance. Regression checks also cover ambiguous names and incomplete paths.

#start("12   /   ROBUSTNESS","Which routes survive a conformer change?")
Starting from 2,286 graph edges, switch one deposited residue alternative at a time. Rebuild the graph at 4 Å with the same component scope. Keep the entry residues and Cu601 fixed. Compare complete minimum-hop route sets by residue label, checking uniqueness within this structure.
#image("figures/task_11D/conformations.pdf",width:94%)
#cap[*Figure 2.* Public 6IQZ. Upper panel shows gains and losses relative to default. Lower panel counts starting residues whose minimum-hop path sets changed. Each column represents a separate perturbation.]
Thirteen of 20 switches changed edges. Across cases we counted nine gains and fourteen losses. None of the 240 comparisons changed the minimum-hop route set. A separate SciPy distance calculation and enumeration along decreasing hop distance checked counts and obligatory intermediates.
#note[*Limits.* Fixed starts exclude changes in projected entry. Simultaneous alternatives, continuous motion, other cutoffs and changes to atomic lengths remain untested by this comparison. No statistical population or electronic weight is assigned.]
== Reproduce from the checkout
Run each module below with the project Python environment. Use the Typst Python binding for the report. JSON and logs are under results/task_11D. The orientation fixture is synthetic. The structural benchmarks verify the public input digest.
```
python -m benchmarks.landmarks11d
python -m benchmarks.continuity11d
python -m benchmarks.conformations12d
python -m pytest -q
python -m benchmarks.report11d
```
Standalone tests passed 498 with 17 optional skips. With the optional backend 515 passed. Three historical expected failures remain in each run. Internal review supports exploratory use. Experimental interpretation and electronic weighting remain pending.
