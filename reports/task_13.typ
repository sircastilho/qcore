#include "style11.typ"
#set document(title:"Q-CoRe | Synthetic barrier limits")
#tag[TASK 13   /   ATTENUATION AND IDENTIFIABILITY]
= When is exponential decay enough?
#note[*Conditional benchmark.* At a 0.50 nm rectangular barrier with 1 eV excess above a 1 eV incident energy, solving the boundary conditions gives 0.02355 transmission. The bare exponential gives 0.00596. The missing interface factors matter even when the decay rate is correct.]
#image("figures/task_13/barriers.pdf",width:100%)
#cap[*Figure 1.* Synthetic equal-mass, identical-lead scattering. Left, one-layer probability on a log scale. Right, the ratio to the leading exponential. Labels specify energy above the incident particle energy. The scan covers 201 widths per barrier. No molecular or experimental input enters these curves.]
== What is being compared?
An isolated one-dimensional model separates three quantities: evanescent amplitude, exponential probability factor and transmitted flux. In a constant forbidden region of width $d$, potential excess $U=V-E>0$, and mass $m$, the stationary equation gives
$ psi'' = kappa^2 psi, quad kappa=sqrt(2m U)/ℏ. $
The decaying solution contributes $exp(-kappa d)$ in amplitude. Squaring it gives $exp(-2 kappa d)$. The corresponding probability decay coefficient is $beta=2 kappa$. With energy in eV and length in nm, $kappa$ is approximately $5.12317 sqrt(U/"eV")$ per nm for the benchmark mass. A decaying solution alone carries no transmitted flux. Interface matching requires both exponential solutions.
The 11I and 11J area weights used a chosen inverse length. Numerical similarity to this model does not determine a molecular barrier, effective mass or physical current. The synthetic model deliberately excludes tip shape, orbitals, bias integration, solvent, inelastic transport and redox kinetics.

#start("02   /   FORWARD MODEL","Boundary matching and multiple layers")
In the left lead use incident amplitude one and reflected amplitude $r$. In the right lead use outgoing amplitude $t$ only. Both leads have wave number $k=sqrt(2m E)/ℏ$. Continuity of the wave function and derivative propagates the column $(psi,psi'/k)$ across layer j by
$ M_j=mat(cosh x_j, (k/kappa_j) sinh x_j; (kappa_j/k) sinh x_j, cosh x_j), quad x_j=kappa_j d_j. $
Write $M=M_n dots M_1=mat(A,B;C,D)$. Unit determinant and identical leads give
$ T=abs(t)^2=4/((A+D)^2+(B-C)^2) = 1/(1+((A-D)^2+(B+C)^2)/4). $
Factor out $exp(x_j)$ before matrix multiplication, renormalize the product at every step and retain the accumulated logarithm. Use the last identity with a stable logarithmic sum. At 200 nm and 1 eV excess the binary64 probability underflows while its log remains finite below −2,000. A reported zero at that scale does not prove a forbidden channel.
== Single-layer check
Substituting one layer yields
$ T=(1+ (E+U)^2/(4 E U) sinh^2(kappa d))^(-1). $
At large action the ratio to the bare exponential tends to $16 E U/(E+U)^2$. At 1 eV incident energy the two plateaus in Figure 1 are 4 and 2.56. At zero width both probabilities equal one. For small positive width exact reflection starts quadratically, whereas the exponential loss starts linearly.
== Two contiguous layers
Use 0.20 nm at 1 eV excess followed by 0.30 nm at 4 eV excess. The incident energy is 1 eV. For this example:
#tab((2fr,1fr),hd[Dimensionless result],hd[Value],
[Twice the summed action],[8.19706756],
[Exponential probability factor],[0.0002754602],
[Matched probability],[0.0007824615],
[Matched / exponential],[2.840561],
[Matched / product of isolated probabilities],[0.353902])
#cap[*Table 1.* Reversing both layers preserves transmission. Multiplying isolated transmissions discards the original shared boundary conditions. The example does not license multiplying transmissions along a contact graph.]

#start("03   /   INVERSE LIMITS","What can a distance scan determine?")
Let $y_i$ denote the log of a dimensionless synthetic signal with prefactor $A$, unknown offset $d_0$ and displacement $s$ per sample.
$ y_i = (ln A-beta d_0) - (beta s)i. $
The nine samples at indices 0 through 8 satisfy $y_i=1-0.25i$ in all three cases below.
#tab((1fr,1fr,1fr,1fr),hd[Log prefactor],hd[Offset / nm],hd[Step / nm],hd[β / inverse nm],
[2],[0.1],[0.025],[10],
[3],[0.2],[0.025],[10],
[2],[0.2],[0.050],[5])
#cap[*Table 2.* A calibrated displacement identifies the slope in physical units. The prefactor and absolute distance offset remain confounded. Repeated identical positions cannot identify a slope.]
The fitted slope is recovered by centered, range-scaled least squares. A physical interpretation would additionally require calibrated axial displacement, measurement mode, current and bias metadata, uncertainty, a justified barrier model and evidence for a constant prefactor. Lateral pixel pitch cannot replace axial calibration.
== Independent checks
A separate reviewer solved the complex boundary equations directly as a 12 × 12 real system using decimal arithmetic at 60 and 90 digits. Eight cases cover layer reversal, equal widths, zero thickness, equal-barrier subdivision and isolated layers. The reference checks flux conservation. Regression tests compare probability and exponential factor to relative tolerance 2 × 10⁻¹⁴. Further checks use 100 seeded single-layer and five-layer examples (seed 130), splitting and reversing barriers. These tests cover sub-barrier propagation in equal leads only.
== Reproduction and decision
Use mass 9.1093837139 × 10⁻³¹ kg, Planck constant 6.62607015 × 10⁻³⁴ J s and 1 eV = 1.602176634 × 10⁻¹⁹ J. Run from the project environment.
```
python -m benchmarks.attenuation13
python -m benchmarks.oracle13
python -m benchmarks.identifiability13
python -m pytest -q
python -m benchmarks.report13
```
#note[Local technical checks only. Standalone 596 passed with 17 optional skips. Integrated 613 passed. Both retain three historical expected failures. Numerical data and logs are stored under results/task_13. The report compiler requires the Typst binding.]
The 08A conductance and rate branches remain independent. No product with Marcus rates, assignment of residue-specific parameters or production change was made. The next technical check should vary uncertainty in the displacement calibration and assess curvature before considering fitted coefficients.
