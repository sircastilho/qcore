#include "style11.typ"
#set document(title:"Q-CoRe | Finite tips and accessible residues")
#tag[TASK 11H   /   SYNTHETIC PROBE GEOMETRY]
= Which residue reaches the tip first?
#note[*Apex position alone does not determine the entry.* Above the centroid of public 6IQZ, spherical radii of 0.35, 0.70 and 1.40 nm select Lys408, Pro344 and Thr346 respectively. The minimum path to each copper changes from four to five to six contacts. The four targets remain tied at this particular position.]
#image("figures/task_11H/tips.pdf",width:100%)
#cap[*Figure 1.* Minimum apex height above a plane for rigid probes. Crosses mark the same lateral center. Heights are geometric. An infinite conical flank can contact the molecule from outside its projected footprint. The isolated lower hemisphere has no shaft. Neither model represents measured STM current or feedback.]
== Fixed frame and components
Use bilirubin oxidase PDB 6IQZ v2.2, chain A, model 1 and default residue conformers. Match the 11G lateral origin using all 4,257 protein and copper sites. Only the 4,253 standard amino-acid sites enter the collision calculation. Represent C, N, O and S by Bio.PDB spheres with radii 0.170, 0.155, 0.152 and 0.180 nm. Set the lowest sphere surface at zero, on an ideal support. Keep the deposited orientation. No relaxation, explicit solvent, substrate atoms or electronic properties enter the calculation.
The synthetic grid has 81 × 81 positions at 0.10 nm pitch, from −4 to 4 nm in each lateral direction. Height zero means the support controls the apex. Report the residue providing the maximum and preserve all exact ties. No inter-residue ties occurred on this grid.

#start("02   /   MATHEMATICS","Computing the contact envelope")
Let $rho$ be lateral distance to a site of height $z$ and radius $a$. A rotationally symmetric tip rises by $g(u)$ at radial distance $u$ from its apex. The closest laterally aligned point on each ring maximizes the atomic height. For every site compute
$ F(rho,a) = max_(u >= 0, abs(rho-u)<=a) [sqrt(a^2-(rho-u)^2)-g(u)] , quad H=max(0,max_i (z_i+F_i)). $
Only points in the tip domain participate. Empty intersections give $-infinity$. This morphological dilation follows the geometric approach in J. S. Villarrubia, J. Res. NIST 102, 425–454 (1997), doi:10.6028/jres.102.030.
== Closed forms
For a flat disk of radius $R$, $g=0$ inside the disk. Use $F=sqrt(a^2-max(0,rho-R)^2)$ when $rho<=R+a$. For a lower hemisphere, $g=R-sqrt(R^2-u^2)$ up to $R$. At tangency the two centers lie on a common normal and the radii add. Thus with $b=R+a$,
$ F=sqrt(b^2-rho^2)-R, quad rho<=b. $
A rounded cone follows the spherical cap to $u=R cos theta$, then the tangent of slope $cot theta$. Its expanded cap ends at $rho=b cos theta$. For larger radii use
$ F=b sin theta-R-(rho-b cos theta) cot theta. $
The sharp cone is the limit $R=0$. Half-angles are measured from vertical. The cone extends indefinitely. Its axial reach differs fundamentally from the finite probes.
#tab((1.65fr,1fr,1fr,1fr),hd[Tip],hd[Active],hd[Entry changed],hd[Cu set changed],
[Flat 0.35 nm],[3,880],[0],[0],
[Sphere 0.35 nm],[3,880],[521],[220],
[Sphere 0.70 nm],[4,768],[1,768],[787],
[Sphere 1.40 nm],[6,125],[2,935],[1,646],
[Cone 30°],[6,495],[1,850],[868],
[Rounded 0.35 nm, 30°],[6,541],[1,546],[788])
#cap[*Table 1.* Changes relative to the flat disk among 3,880 jointly active centers. The 11G graph uses 4 Å heavy-atom contacts and allows other copper intermediates. Compare the full set of targets with fewest hops from the first residue. The 11G point-site disk itself had only 3,460 entries. Atomic radii extend the reach here.]

#start("03   /   MULTIPLE RESIDUES","How much of each residue is visible?")
At each lateral sample retain only the highest sphere surface $h$ and its residue. For a flat 0.35 nm disk lifted vertically by $L$ above first contact, include samples with $0<=H+L-h<=0.10$ nm. This window is an exploratory parameter. Count projected area $A_r$ once per visible location. Where the total is positive compute
$ p_r=A_r / sum_j A_j, quad N_"eff"=1 / sum_r p_r^2. $
#image("figures/task_11H/visible.pdf",width:100%)
#cap[*Figure 2.* Effective residue count at three lifts. Gray means no eligible samples. At 0.12 nm the imposed gap exceeds the window everywhere by construction. This does not imply vanishing current.]
At 0.01 nm integration pitch, 3,846 positions had visible area at contact and 973 included multiple residues. At 0.05 nm lift these counts fell to 3,841 and 471. A tiny contact patch may miss every integration midpoint. The 34 active centers without resolved area at zero lift remain undefined.
#image("figures/task_11H/area.pdf",width:82%)
#cap[*Figure 3.* Local midpoint integration at seven fixed centers, using six pitches from 50 to 1.25 pm. All seven matched the full map at 10 pm. The largest effective-count change between the finest two pitches was below 0.00028. This check does not certify convergence everywhere.]
At (0, 0.5) nm, Glu261 and Phe341 supply 54.93% and 45.07% of the projected area at the finest pitch. Effective count is 1.981. At the origin only Lys408 contributes. These fractions exclude occluded sites and express geometry alone.

#start("04   /   REPRODUCIBILITY","Sampling and independent validation")
#image("figures/task_11H/sampling.pdf",width:100%)
#cap[*Figure 4.* Nested flat-disk samples over the same 8 nm field between outermost centers. Pixel edges extend half a pitch beyond the centers. Changing sampling pitch does not change the physical tip radius.]
Reconstruct the 0.05 nm lattice by nearest sample, resolving midpoint ties toward the larger index. Across the whole field including support, pitches of 0.10, 0.20 and 0.40 nm yield mean absolute height differences of 0.0568, 0.1083 and 0.2024 nm. The peak remains 6.0913 nm in all four scans. Agreement on the peak alone misses substantial spatial differences.
== Shape comparison at first contact
At 0.35 nm aperture and zero lift, 1,043 centers resolve all six profiles. Multiple residues occur at 189 flat, 182 conical, 147 rounded and 147, 156 and 149 spherical centers in order of increasing radius. This subset excludes many flank contacts.

== Independent numerical check
A separate reviewer maximized each feasible radial section by 140 ternary-search iterations using 90-digit decimal arithmetic and binary64 trigonometric slope. Tests cover 720 randomized cases (seed 118) and 324 directed cases. Initial endpoint cancellation in the reference required factored roots and increased precision. The first analytic version failed 12 support and 12 height checks near rounded sums of radii. A compensated sum recovers the lost residual. One new test pair initially chose a sum rounding in the wrong direction. The corrected fixture preserves the intended inequality.
#note[*Final checks.* All 1,044 reference cases passed at an absolute comparison tolerance of 10⁻¹¹ nm. Maximum finite difference was 1.78 × 10⁻¹⁵ nm. Standalone 528 passed and 17 optional checks skipped. Integrated 545 passed. Both retain three historical expected failures.]
== Reproduction
Use the project Python environment and Typst binding. Run the following modules separately with #raw("python -m benchmarks.") as prefix, in order.
```
maps11g     oracle11h   area11h     probe11h
visible11h  curved11h   targets11h  figures11h   report11h
```
Run #raw("python -m pytest -q"). Inputs and versions are recorded in results/task_11H. The analytic oracle and local area check are separate implementations. Pose and contact graph assumptions are shared. No production settings changed. Further work should test aperture size and edge convergence before physical weighting.
