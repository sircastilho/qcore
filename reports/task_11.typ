#include "style11.typ"
#set document(title:"Q-CoRe | Calibrated orientation search")
#tag[TASK 11     /     Q-CoRe     •     KonoLab]
= Which orientations fit a molecular footprint?
We implemented a calibrated search for rigid poses. Given one selected structure and a numeric map, the software returns candidate rotations and translations. A separate scoring step asks whether surface preferences change their ranking. Both steps preserve alternatives. No measured STM map was used in validation.
== Measurement and model
At row $r$, column $c$, the pixel centre is $o+r v+c u$. The two directed steps are converted to nm. Threshold the channel at or above a declared value, then intersect with source validity and the optional region of interest to obtain $M$. Use only physical calibration. The offline preview rectangle must match the source hashes, model and profile. A display image alone cannot define a quantitative scale.

For selected site centres $x_i$ in nm, subtract their mean and apply a proper active rotation $R$. Project onto xy, fill the convex hull and optionally dilate it by a disk of radius $b$ in nm. Evaluate the result at pixel centres. This simple broadening control fills concavities and ignores height-dependent tip response. It is a sensitivity parameter, not a measured instrument resolution.
$ H_R = "conv"{P_(x y) R(x_i - overline(x))} ⊕ D_b, quad J(R,t) = abs(M inter (H_R+t))/abs(M union (H_R+t)) . $
The disk addition denotes a Minkowski sum. Count intersections by full linear FFT correlation rounded to integers. Each shift places the projected centroid on a pixel centre. All template pixels contribute to the denominator, even outside the image, invalid regions or crop. Clipping the molecule with a tight region can therefore bias the ranking.
== Sampling and retention
The bank contains identity and seeded random proper rotations, or explicit matrices. Retain positive overlaps within an absolute tolerance of the peak, with each shift and rotation recorded. Optional refinement keeps the full bank and perturbs the top 12 rotations about each laboratory axis in both directions at 15°, 8°, 4°, 2° and 1°. At every scale the shift is optimized again. The score cannot decrease, although angular error can increase.
#note[*Interpretation* \ A high overlap is compatible with very different hidden sites. The tolerance defines a sensitivity set, not a confidence interval. The recovered z origin is set by the lowest atomic centre. Absolute separation from the substrate remains unknown.]

#start("11    /    INDEPENDENT TESTS","When the correct rotation is missing")
#image("figures/task_11/validation.pdf",width:100%)
#cap[*Figure 1.* A, synthetic polygon. B, Gaussian noise (σ = 0.32, seed 11481), excluded distractor rows and missing samples. C, peak overlap for seven scenarios. Orange marks a misspecified footprint model.]
A separate implementation used directed polygon edges, explicit segment distances and a histogram of all overlapping translations. On a 46 × 53 image with 0.11 nm row and 0.08 nm column steps, the exact retained index sets matched and scores agreed within $10^(-12)$. The true pose used 30° about x then 37° about z and centre (20, 27). With the truth among five candidates, the noisy peaks at thresholds 0.3, 0.5 and 0.7 were 0.4745, 0.7033 and 0.7871. All three recovered the pose.

Ignoring a simulated 0.14 nm dilation selected the wrong tilt with overlap 0.7688. Two planar alternatives tied at 1.0 and displaced a hidden probe by 0.20 nm. The first figure render failed without a display and was repeated with a noninteractive backend.
== Blind synthetic challenge
#tab((1fr,1fr,1.4fr,1.4fr),hd[Seed],hd[Initial bank],hd[Angle before],hd[Angle after],
[11],[128],[179.71°],[169.60°],[12],[128],[169.29°],[1.66°],[13],[128],[179.25°],[164.06°],
[11],[1,024],[176.17°],[5.12°],[12],[1,024],[9.78°],[1.74°],[13],[1,024],[11.55°],[3.02°])
#cap[*Table 1.* Clean asymmetric polygon with no injected truth. Angular error uses the trace of the relative rotation. All six refined solutions recovered the centre. Two remained severely misoriented. The three larger banks achieved refined overlaps of 0.980, 1.000 and 0.997.]
The larger banks improved this example. Three deterministic seeds on one shape do not establish a general success rate. In particular, matching a discretized outline exactly still permits residual angular error.

#start("11    /    PUBLIC STRUCTURAL CONTROL","Propagating orientation ambiguity")
#image("figures/task_11/public.pdf",width:100%)
#cap[*Figure 2.* A, synthetic silhouette of 6IQZ with retained Cu601 projections. The star marks the geometric winner and the circle the 0.35 nm analysis disk. B, conditional preference versus overlap. The star marks the highest conditional score.]
The PDB 6IQZ revision 2.2 control used the first model and 4,257 standard amino-acid and metal sites, selected at residue-level conformers. The deposited xy silhouette was constructed independently on a 101 × 101 array with 0.10 nm pitch. The correct identity rotation was in the 128-member bank (seed 11, no refinement). With threshold 0.5 and tolerance 0.10 the exact match at (50,50) was accompanied by 53 alternatives. Eight distinct rotations were represented. Cu601 projections spanned 1.895 nm in maximum pairwise distance.
== Optional interface hypothesis
$ c_i=(A_i exp(-z_i/ell))/(sum_j A_j), quad S=w_J J+w_H H_s sum_i c_i h_i P_i-w_Q Q_s sum_i c_i q_i . $
Use 128 sphere samples per atom with Biopython radii and a 0.14 nm probe for exposed area $A_i$. Binary labels mark selected nonpolar side-chain carbon and sulfur sites, Lys/Arg terminal N (+1) and Asp/Glu carboxyl O (−1). The example uses weights (1,3,3), surface charge label −1, hydrophobicity 0.5, decay 0.5 nm and a central Gaussian hydrophobic patch of width 1.5 nm. The geometric winner remained first. These labels describe a scenario and supply no electrostatic potential or adsorption free energy.
== Technical decision
Accept for hypothesis generation. Require calibrated acquisitions, independent orientation landmarks and tip characterization before assigning experimental regions. The CLI, tests and reproduction record follow.
#pagebreak()
#include "replay11.typ"
