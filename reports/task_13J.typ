#include "style11.typ"
#set document(title:"Q-CoRe | Conditional order across branches")
#tag[TASK 13J   /   SYNTHETIC DOMAIN COMPARISONS]
= Can the ranking reverse?
#note[*Yes, even with disjoint signal bands.* A lower conductance implies a smaller width on the increasing branch and a larger width on the decreasing branch. Equal conductances imply equal widths only when a shared branch is imposed or only one width exists.]
== What is held fixed
Use the 13I idealized known width $a=0.24$ eV and detuning $D=0.35$ eV. Let $p=sqrt(a^2+4D^2)$ and normalize the linear conductance to its maximum. For each domain i assume a common positive directional rate multiplier M in inverse seconds per eV:
$ u(b)=(2(a+p)b)/(b^2+2a b+p^2), quad k_i=M b_i. $
This is an ordering control. Differences in transfer scale, reorganization energy, temperature or redox offset can invalidate the common multiplier. No experimental rate is calculated.
== Attainable comparisons for A versus B
#table(columns:(1.25fr,1.25fr,1fr,1fr,1.2fr),[Band A],[Band B],[Both small],[Both large],[Any pairing],
[0.2–0.3],[0.6–0.7],[<],[>],[< or >],
[0.5],[0.5],[=],[=],[All three],
[0.3–0.6],[0.5–0.8],[All three],[All three],[All three],
[0.3–0.5],[0.5–0.7],[≤],[≥],[All three],
[0.95–1.1],[1],[≤],[≥],[All three],
[0],[0.1–0.4],[<],[Absent],[<],
[0–0.2],[0.5–0.8],[<],[>],[< or >],
[1.1–1.2],[0.1–0.3],[Absent],[Absent],[Absent])
#cap[Table 1. All three means less, equal and greater are each feasible. A weak inequality includes equality. Absent means no admissible pair. Bands are closed fractions of peak conductance and are varied independently within support. No occurrence probabilities are attached.]

#start("02   /   ORDER LOGIC","Why a gap in the order set matters")
The derivative of u has the sign of $p^2-b^2$. Small widths occupy zero through p. Large widths occupy p and above. Both branches share the width p only at unit normalized conductance. At zero only the small branch is finite.

For a fixed branch, intersect both bands with its support. Use $[0,1]$ on the small branch and $(0,1]$ on the large branch. If either intersection is empty there is no comparison. For the increasing branch,
$ A < B " is feasible iff " inf A < sup B, $
$ A = B " is feasible iff " A inter B != emptyset. $
Here A and B on the right denote admissible normalized input sets. Exchange A and B for the reverse strict comparison. Reverse the inequalities for decreasing widths. In mixed pairings the small width cannot exceed the large one. Equality requires both inputs to reach one. A strict comparison is also feasible unless both are confined to one.

Union the two same-branch comparison sets when the common branch is unknown. Union all four when branch choices are independent. A pair of opposite strict outcomes need not admit a tie. Taking a continuous envelope of the width sets would incorrectly add ties in the separated example.

== Independent checks and limits
An independent reviewer split 16 test bands at their combined endpoints, sampling exact rational cut points and two interior representatives per segment. A monotone rank coordinate u on the small branch and $2-u$ on the large branch preserves the common peak. All 1,024 ordered band and branch combinations agreed, including adjacent floating-point endpoints. The reference shares the model's monotonicity assumption. It checks comparison logic independently of rounded root calculation.

== Reproduction
#raw("python -m benchmarks.orders13j\npython -m pytest -q tests/test_orders13j.py\npython -m pytest -q",block:true)
See #raw("results/task_13J/orders.json") for all pairings. Standalone 669 passed, 31 skipped and three expected failures. Integrated 698 passed with five expected failures. Initial pytest iterator warning corrected by materializing the four parameter pairs. No production changes. Shared calibration uncertainty requires a joint support calculation.
