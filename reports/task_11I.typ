#include "style11.typ"
#set document(title:"Q-CoRe | Aperture, distance and residue participation")
#tag[TASK 11I   /   SYNTHETIC STRUCTURAL SENSITIVITY]
= Which residues dominate a projected area?
#note[*Two independent controls.* A wider observation aperture generally includes more residues. Giving more weight to smaller vertical gaps usually concentrates participation. A uniform lift changes the total weight but cancels from the fractions if the sampled region stays fixed.]
#image("figures/task_11I/flat.pdf",width:100%)
#cap[*Figure 1.* Flat disk with fixed physical radius 0.35 nm. Rows vary the observation radius. Columns increase an assumed inverse length. Gray denotes no sampled protein area. Color saturates above six effective residues. No experimental STM signal was used.]
== Structural model
Public 6IQZ v2.2, chain A, model 1, supplies 4,253 standard amino-acid atoms in 535 residues with default conformers. The lateral origin is the centroid including four copper sites. Only the protein spheres enter the upper envelope. Radii for C, N, O and S are 0.170, 0.155, 0.152 and 0.180 nm. Keep the deposited orientation and place the lowest surface at zero. Use an 81 × 81 scan at 0.1 nm pitch and 0.01 nm midpoint integration inside each aperture.
The top atom at each sample assigns its projected area to one residue. No hard gap window is applied in the exponential screen. The earlier 0.10 nm window is a separate comparison. At the center, it selects Lys408 alone. With all visible samples the effective count is 3.202 at zero decay and 1.043 at 20 inverse nm.

#start("02   /   MODEL AND CONTROLS","What does an exponential weight measure?")
At a scan center let $H$ be the first nonintersecting apex height and $g(u)$ the tip rise at lateral distance $u$. For visible sample $j$ with surface height $h_j$, vertical lift $L$ and projected area $Delta A$, define
$ d_j=H+g(u_j)+L-h_j, quad W_r=Delta A sum_(j in r) exp(-beta d_j). $
$ P_r=W_r / sum_s W_s, quad N_"eff"=1 / sum_r P_r^2. $
The effective count is dimensionless. The total weight has units of area. Subtract the minimum gap before exponentiation and restore its contribution in the log total. This avoids numerical loss under uniform lift. Empty apertures have undefined fractions. At fixed samples, $W_r(L)=exp(-beta L) W_r(0)$ for every residue. At 10 inverse nm a 0.10 nm lift leaves 36.79% of the weight and exactly the same fractions.
== Paired comparison
Keep the physical disk and spherical radius at 0.35 nm. The cone and rounded cone have 30° half-angle from vertical. The rounded apex has 0.35 nm curvature radius. Set height using the full face before restricting the observation radius. Match the same 3,352 resolved centers across all shapes and apertures.
#tab((1.6fr,1fr,1fr,1fr,1fr),hd[Shape / aperture],hd[β = 0],hd[β = 5],hd[β = 10],hd[β = 20],
[Flat / 0.15],[1.834],[1.433],[1.264],[1.135],
[Flat / 0.25],[2.507],[1.703],[1.398],[1.200],
[Flat / 0.35],[3.387],[2.000],[1.533],[1.255],
[Sphere / 0.35],[3.387],[1.931],[1.506],[1.245],
[Cone / 0.35],[3.387],[1.868],[1.472],[1.236],
[Rounded / 0.35],[3.387],[1.938],[1.510],[1.246])
#cap[*Table 1.* Mean effective count. Radii in nm, β in inverse nm. Observations overlap spatially and are not independent replicates. The four values of β are exploratory scenarios without experimental calibration.]
For the flat 0.35 nm aperture, the leading residue changes at 2,173 of 3,351 positions with a unique leader at both endpoints. One tied case is excluded. Effective count increases at 57 of 3,352 centers. A smaller but closer patch can gain enough weight to balance a larger distant patch. Monotonic concentration is therefore not a general property.
#note[*Scope.* Weighting visible projected area is a conditional geometric descriptor. It does not estimate individual electron transmission, current fractions, barrier heights or reorganization energies.]

#start("03   /   DISTANCE","Face clearance differs from vertical lift")
#image("figures/task_11I/lift.pdf",width:100%)
#cap[*Figure 2.* Left, minimum Euclidean face clearance across protein sites above the centroid. Right, the predicted ratio of total vertical weights on a fixed aperture. Different geometric questions yield different responses to lift.]
For a sphere of radius $a$ with lateral separation $rho$ and center height $z$ relative to the apex, the minimum signed margin to the face is
$ D=min_u sqrt((rho-u)^2+(z-g(u))^2)-a. $
For a disk of radius $R$, this reduces to $sqrt(max(0,rho-R)^2+z^2)-a$. For a lower hemisphere project onto the circular arc. For the rounded cone check both the cap and the ray tangent at $R cos theta$. A sharp cone uses the ray from the origin. Only the modeled face participates. There is no shaft, and these individual site distances do not enforce occlusion.
#tab((1.35fr,1fr,1fr,1fr),hd[Face],hd[L = 0.05],hd[L = 0.10],hd[Nearest at 0.10],
[Flat],[0.05000],[0.02970],[Pro344],
[Sphere],[0.04980],[0.07996],[Pro344],
[Cone],[0.04821],[0.09712],[Lys408],
[Rounded],[0.04980],[0.07912],[Pro344])
#cap[*Table 2.* Clearances and lifts in nm at the lateral origin. All four start at Lys408. An atom outside the disk projection can approach its exposed rim as the face rises. A closed shaft would impose different constraints.]
== Validation
At (0, 0) and (0, 0.5) nm, four shapes and three lifts yielded 102,072 atom comparisons. Numerical minimization of the radial section agreed within 2.67 × 10⁻¹⁵ nm. The implementation and this numerical check share one author. A separate reviewer integrated the flat profile locally at seven centers and four decay values. All 28 comparisons agreed within 10⁻¹² for fractions, effective counts and weighted areas. Maximum fraction difference was 4.45 × 10⁻¹⁶ or less.

#start("04   /   EDGE CONVERGENCE","Recovering narrow visible patches")
#image("figures/task_11I/rim.pdf",width:100%)
#cap[*Figure 3.* Previous flat-disk hard-window benchmark. Left, number of previously unresolved positions detected. Right, worst relative area error for the 31 single-lens cases. Pitch is a numerical integration step, not microscope resolution.]
At 34 of 3,880 active disk centers the 11H midpoint grid missed the entire near-contact patch. For each atom, intersect its projected disk above the threshold $H-0.10$ nm with the tip disk. For atom height $z_i$, use radius $sqrt(a_i^2-max(0,H-0.10-z_i)^2)$ when the radicand is positive. Circular segment areas give the individual lens areas. All 34 have positive area.
The first pitch detecting every case was 0.15625 pm. Worst single-lens relative error was still 67.56%. At 0.004883 pm it fell below 0.096%. Thirty-one positions contain a single lens. Two contain two lenses assigned to the same residue. The remaining two lenses are disjoint, giving Ser284 68.92% and Asp285 31.08% at (2.8, 1.9) nm. Thus the hard-window count becomes 974 multi-residue positions among 3,880. This supplements prior files. Nine missing ungated samples at the largest aperture remain excluded from numerical weighting.
== Reproduction and review
Use the 11H probe and visible outputs, then run each module below with the prefix #raw("python -m benchmarks.") in the project environment.
```
probe11h    visible11h   rim11i       rescue11i
distance11i oracle11i    weights11i   check11i
figures11i  report11i
```
The last module needs the Typst binding. Run #raw("python -m pytest -q"). JSON, arrays and logs are in results/task_11I. Standalone 541 passed, 17 optional skips. Integrated 558 passed. Three historical expected failures remain in each. No production changes. Further work should test adaptive integration and shaft geometry before fitting physical models.
