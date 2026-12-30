#include "style11.typ"
#set document(title:"Q-CoRe | Interface sensitivity and synthetic orientation recovery",date:none)
#tag[TASK 19B   /   INTERNAL VALIDATION   ·   SYNTHETIC TARGETS]
= Can surface preferences recover the correct residue?
#note[*No first-ranked recovery in six off-bank searches.* Adding surface terms changed which pose won. Even the improved rotations could place the wrong residue under the probe. When the correct rotation was supplied, nine scoring rules recovered all six central entries. The strongest weighting displaced two correct fits.]
#image("figures/task_19B/angles.pdf",width:100%)
#cap[*Figure 1.* Rotation error in degrees, rounded to whole degrees. Darker cells indicate larger errors. Each half repeats the three generating poses with two nested search sizes. The right half supplies the true rotation and recomputes retention. Zero denotes recovery to numerical precision. The 120 rankings share targets and candidates.]
== Scope of the evidence
Task 19 found failures using geometric overlap. We fixed ten comparisons in revision 0fd2b1c before rescoring these known failures. They test sensitivity to imposed preferences. The target generator contains no surface physics. This design cannot identify which surface model describes an experimental preparation.

*Decision.* Retain alternatives. Withhold a unique residue assignment in all twelve pools under the predeclared disagreement rule. This conservative rule also abstains on exact positive controls. It requires validation on independent data before operational use.

#start("02   /   METHODS","Geometry and surface scoring")
== Reference frame and synthetic targets
Use deposited 6IQZ v2.2, model 1, chain A, 4,257 selected amino-acid and Cu sites from the Task 19 audit. Center on the arithmetic mean, rotate by extrinsic xyz angles in degrees A (17, −33, 62), B (48, 29, −110), C (129, 15, −8), translate laterally to (0.2, −0.3) nm and set the lowest height to zero. Mark pixel centers inside the projected convex hull using Delaunay membership. The Task 11 grid spans ±5 nm in 0.1 nm steps, with rows increasing toward negative y.

Search 128 and 512 rotations with seed 11 and integer pixel shifts. Retain intersection over union $J=abs(M inter P)/abs(M union P)$ within 0.10 of the maximum for target M and projection P. Adding the generating rotation gives maximum one. Refilter at 0.90 including all its qualifying shifts. Earlier discarded poses cannot qualify because the old cutoff was at most 0.90.
== Preference model
With exposed area $A_i$ in nm², height $z_i$ in nm, hydrophobic label $h_i$ and signed site label $q_i$, define dimensionless terms
$ c_i = A_i/(sum_j A_j) exp(-z_i/0.5), quad H=sum_i c_i h_i, quad Q=sum_i c_i q_i. $
Areas use 128 spiral samples per sphere, Bio.PDB radii enlarged by 0.14 nm and exclusion by neighboring spheres. H labels side-chain C and S in Ala, Val, Ile, Leu, Met, Phe, Trp and Pro. Positive sites are Lys NZ and Arg NH1/NH2. Negative sites are Asp OD1/OD2 and Glu OE1/OE2. All other charge labels start at zero.

Add to J the following terms in Figure 1 order.
#tab((1fr,1fr,1fr,1fr),hd[Rule],hd[Addition],hd[Rule],hd[Addition],
[outline],[0],[reversed],[$1.5H-3Q$],
[hydro],[$1.5H$],[patch],[$1.5P_h+3Q$],
[negative],[$3Q$],[histidine],[$1.5H+3Q'$],
[positive],[$-3Q$],[weak],[$0.5H+Q$],
[combined],[$1.5H+3Q$],[strong],[$4.5H+9Q$])
#cap[Table 1. The patch multiplies each H contribution by a Gaussian of lateral distance to the map origin with standard deviation 1.5 nm. Negative substrate favors positive labels. It is a qualitative scenario for pyrene-tetrasulfonate-treated graphene. No charge density, potential or adsorption energy is fitted.]

#start("03   /   RESULTS","Entry identity and probe displacement")
Measure rotation error by the principal angle of $R R_0^T$ and lateral error by Euclidean center displacement. Entry is the highest amino-acid center in a closed disk of radius 0.35 nm at the reference center. Use fixed source order on height ties and input order on score ties. Probe offsets are ±0.1 nm along either lateral axis.
#tab((1fr,1.4fr,1fr,1fr,1fr,1fr),hd[Bank],hd[Hits / pool],hd[Entries],hd[Winner],hd[Error °],hd[First hit],
[A128],[0 / 2287],[175],[Tyr169],[100.4],[absent],
[A512],[31 / 1754],[169],[Pro423],[7.2],[8],
[B128],[3 / 378],[62],[Gln182],[175.4],[55],
[B512],[5 / 1671],[162],[Gln182],[175.4],[137],
[C128],[26 / 679],[88],[Pro23],[12.6],[10],
[C512],[27 / 2948],[220],[Pro23],[12.6],[10])
#cap[Table 2. Combined negative interface, original banks. Hits count rotation–shift pairs with the correct central residue. Entries count distinct central labels. First hit is the one-based rank. Targets are A Pro263, B Arg75 and C Gln22. Lateral error is zero for A512 and 0.10 nm otherwise.]
== Three distinct failure modes
*A · Coverage.* No reranking of A128 can recover Pro263. A512 gives Pro263 after a negative x probe shift, despite Pro423 at center. Even the true A pose changes to Asp265 at positive y. Strong weighting selects Tyr169 at J = 0.9195 over an exact fit in both augmented A banks.

*B · Stable error.* Gln182 persists for all five tip positions with the combined rule. In the alternative $Q'$ scenario, both ND1 and NE2 receive +1 labels only when both lie farther than 0.30 nm from every Cu. Six of 16 His change (48, 139, 205, 262, 445, 465). This illustrative perturbation changes the winner to Pro158 at 25.3° in both banks. It establishes neither protonation state nor coordination.

*C · Translation tie.* Both combined winners at equal score have Pro23 centrally. At (0.3, −0.3) nm it persists across offsets. At (0.3, −0.4) nm two offsets yield Arg24. Uniform surface terms depend only on height and therefore cannot break this translation tie.

#start("04   /   INTERPRETATION","What the copper projection can establish")
#image("figures/task_19B/cover.pdf",width:100%)
#cap[*Figure 2.* For each Cu source row count nonmetal centers strictly higher and within 0.35 nm laterally of that Cu. True columns show generating poses. Other columns show combined-rule winners. B and C repeat at 512. The JSON also gives maximum vertical separation in nm, undefined for an empty cap.]
Case B changes the count above row 9342 from 53 to 22. This difference follows from orientation. A cylinder of centers omits atomic radii, the probe body and chemistry. Counts cannot establish access, redox activity or an electronic pathway. They never enter ranking.

== Review and reproducibility
Specialists implemented the His and copper diagnostics. A separate reviewer tested the stored ledger using quaternion dot products, lateral distances, Task 19 counts and independent summation for all rankings. Additional tests reconstructed winners and copper counts. This internal review shares the structural input and software environment.

Two initial fixture errors per suite arose during a concurrent rewrite of the ledger. The reader saw eleven groups. Revision 9212010 stages each complete file before replacement. Run one writer and separate analysis from regeneration because the two files are not a single transaction.
#note[Standalone · 663 passed, 31 skipped, 3 expected failures. Integrated · 692 passed, 5 expected failures. Historical Alpha face, maximum and insertion-code cases remain open. The optional backend adds two known peak-resolution cases. No production change or external approval.]
#cap[Python 3.14.11 · NumPy 2.5.5 · SciPy 1.18.1 · Biopython 1.89. Run from the project root with one OpenBLAS thread. Use the project environment and Typst bindings for the final command.]
```
python -m benchmarks.interface19b
python -m pytest -q
python -m benchmarks.plot19b
python -m benchmarks.report19b
```
