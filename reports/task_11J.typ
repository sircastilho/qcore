#include "style11.typ"
#set document(title:"Q-CoRe | Probe bodies and geometric participation")
#tag[TASK 11J   /   CLOSED PROBE CONTROLS]
= What changes when the probe has a shaft?
#note[*Main result.* On identical projected samples under the flat disk, vertical and Euclidean weighting agree. The sharp cone produces the largest mean difference among four tested profiles. These weights describe geometry. They have no experimental calibration.]
#image("figures/task_11J/compare.pdf",width:100%)
#cap[*Figure 1.* Each panel uses 3,871 sampled positions in the deposited 6IQZ view. Axes are x and y in nm. Gray indicates absent samples. Top panels compare vertical and Euclidean weights at contact. Lower panels compare Euclidean weights before and after a 0.10 nm lift. Color saturates above 0.12.]
== Fixed comparison
The 11H model keeps 4,253 standard amino-acid sites from chain A, model 1 of public 6IQZ v2.2. Use default conformers and center laterally on the protein and copper centroid. Upper sphere surfaces supply the visible residue at each midpoint. C, N, O and S radii are 0.170, 0.155, 0.152 and 0.180 nm. Scan 81 × 81 positions from −4 to 4 nm at 0.1 nm pitch. Sample a fixed aperture of radius 0.35 nm at 0.01 nm pitch. First contact uses the full tip envelope, even outside the observation aperture.
Use 0.35 nm flat and hemispherical radii, 30° conical half-angle from vertical and 0.35 nm rounded apex. The cylindrical shafts extend upward indefinitely. Equal projected areas carry weights proportional to $exp(-beta d)$ with a common assumed $beta=10$ per nm. No hard gap gate applies. Absolute log areas and normalized residue shares are retained.

#start("02   /   METRICS","Site proximity and projected weighting")
For an atom at lateral separation $rho$ and height $z$ relative to the apex, subtract its radius $a$ from its center-to-solid distance. With $[x]_+=max(x,0)$ the disk and rounded cylindrical body margins are
$ D_f=sqrt([rho-R]_+^2+[-z]_+^2)-a, $
$ D_s=[sqrt(rho^2+[R-z]_+^2)-R]_+-a. $
The first solid is a disk times an upward ray. The second is the radius-R neighborhood of the axial ray beginning at height R. Raising an upward-closed solid takes a subset of the original solid. Clearance cannot decrease. At the central flat disk, Lys408 reaches first contact. At 0.05 and 0.10 nm lift, Pro344 lies about 0.01476 nm from the shaft. This plateau involves off-axis atoms and does not assign projected area to them.
== On-surface control
Evaluate each visible projected sample as a point with zero radius. For the conical profiles, project onto the admissible ray and any tangent cap and take the smaller distance. For the vertical control use the gap at that lateral sample. Sum weights by residue and divide by the total. Compare distributions by total variation $V=1/2 sum_r abs(p_r-q_r)$.
#tab((1fr,1fr,1fr,1fr,1fr),hd[Tip],hd[Mean metric V],hd[Mean lift V],hd[Metric V > .05],hd[Lift V > .05],
[Flat],[0],[≈0],[0],[0],
[Sphere],[0.03097],[0.02036],[888],[512],
[Cone],[0.10278],[0.01748],[2,595],[271],
[Rounded],[0.03379],[0.01555],[928],[329])
#cap[*Table 1.* Counts refer to dependent spatial samples. The threshold is descriptive. Raising the flat disk multiplies all local weights by the same factor, preserving fractions. For curved surfaces the nearest direction can vary across samples.]
== Counterexample with different decay constants
Two synthetic patches have projected areas 0.02 and 0.01 nm², zero starting gaps and assumed coefficients 20 and 5 per nm. The first fraction $2/(2+exp(15 L))$ crosses one half at $L=ln(2)/15$ nm, about 0.04621 nm. This illustrates an identifiability problem. No coefficients were assigned to real residues.

#start("03   /   REVIEW","Recovering small areas and testing limits")
The ungated flat 11I scan missed nine of 3,880 active positions. Each missing disk overlaps a single projected atomic sphere. All nine assign one residue the entire weight and have effective count one for every tested coefficient. No change was made to the 11I files or the matched 3,871-position comparison.
For disk radius R and projected atom radius a at center separation d, integrate in rings about the atom. For the external lenses here the ring radius s runs from d−R to a. Its intersecting arc angle is
$ alpha(s)=2 arccos((s^2+d^2-R^2)/(2s d)). $
The gap is the height of the sphere at the nearest point of the disk minus its height at s. Integrate $s alpha(s) exp(-beta "gap"(s))$ over s. Adaptive radial integration and Cartesian Gaussian quadrature agreed to within 7.34 × 10⁻¹⁴ relative error across 36 weights. At zero decay, compare to circular segment area. The nine areas range from 0.00000685 to 0.0001041 nm².
== Audit findings
The shaft comparison checked 51,036 cases using the union of the original face and cylinder. A separate reviewer checked the set-inclusion argument and central values. Geometric controls share the same structural selection. The first synthetic heterogeneous implementation lost area ratios when an extreme common loss swamped both logarithms. Four stress tests failed. Subtracting the minimum loss before rounding differences restored the expected ratios. Inputs with unrepresentable absolute log totals are rejected. The original failures are retained.
== Reproduce
Run the following modules in order, each prefixed by #raw("python -m benchmarks."). Use the project Python environment and Typst binding for the report.
```
probe11h  area11h  visible11h  weights11i  edges11j  shaft11j
heterogeneous11j  compare11j  report11j
```
Run #raw("python -m pytest -q"). Machine-readable output and audit records are under results/task_11J. Standalone 560 passed, 17 optional skips. Integrated 577 passed. Three historical expected failures remain in each run.
#note[*Readiness.* Suitable for a local structural comparison. The working tree contains research files beyond the tracked snapshot. A clean reproduction and downstream target audit remain necessary. No physical attenuation constant, conductance or transport mechanism has been established.]
