#include "style11.typ"
#set document(title:"Q-CoRe | Two routes to a synthetic rate crossing")
#tag[TASK 13D   /   SYNTHETIC DOMAIN RANKINGS]
= Why two changes can give the same rate
#note[*Result.* In the 08A fixture, reducing the transfer scale of domain C to about 0.291651 makes its median directional rate match A. Reducing its median conductance from 12 to 3.5 nS also achieves equality, but changes the inferred contact width. The crossing alone cannot identify which quantity changed.]
#image("figures/task_13D/crossing.pdf",width:100%)
#cap[*Figure 1.* Left, change the conductance of C only. Horizontal references show A and B. Right, relative difference between C rates from separate scale and signal perturbations of the same dimensionless magnitude. The small difference reaches about 62 parts per million at x = 1.6. No spatial distance or barrier is assigned to x.]
== Common assumptions
Use three synthetic columns with median conductances 3.5, 8.5 and 12 nS. Each column has offsets −0.1, 0 and +0.1 nS. Set the known width $a=0.24$ eV, detuning $Delta=0.35$ eV, reorganization energy $lambda=0.60$ eV, temperature 300 K and redox level at the chemical potential. The transfer scale s starts at one. Invert the linear conductance for the smaller unknown width b:
$ G/G_0=(a b)/(Delta^2+(a+b)^2/4), quad G_0=2 e^2/h. $
The increasing branch ends at $b=sqrt(4 Delta^2+a^2)$. For this branch the median maps to the middle sample because the inversion and positive scaling preserve order. A and B stay fixed. For C multiply either s or all three conductance samples by $exp(-x)$. No run changes both. The sign convention makes positive x a reduction.

#start("02   /   RATE AND INVERSION","A conditional comparison with an independent check")
The wide-band rate for the stated zero offset is
$ k = (s b)/ℏ integral_(-infinity)^infinity (exp(-(lambda-E)^2/(4 lambda k_B T)))/(sqrt(4 pi lambda k_B T)(1+exp(E/(k_B T)))) dif E. $
The integral is dimensionless. Energies are in eV and the reduced Planck constant is in eV seconds. Reduction and oxidation rates agree at this reference point. They are directional rates and do not represent net current.
#tab((1fr,1fr,1.4fr,1.6fr),hd[Domain],hd[G / nS],hd[Width / μeV],hd[Rate / million per s],
[A],[3.5],[25.76768],[19.88401],
[B],[8.5],[62.58067],[48.29129],
[C],[12],[88.35118],[68.17748])
#cap[*Table 1.* Synthetic medians before the perturbation. The known and inferred widths have different scales.]
For reference domain j, the scale crossing is $x_s=ln(b_C/b_j)$ and the signal crossing is $x_G=ln(G_C/G_j)$. The common nuclear integral cancels in both ratios. Replacing the denominator in the conductance model by a constant would conceal the small displacement between the crossings.
#tab((1fr,1fr,1fr,1fr),hd[Pair],hd[Scale x],hd[Signal x],hd[Difference],
[C and A],[1.23219855],[1.23214368],[0.00005487],
[C and B],[0.34486308],[0.34484049],[0.00002259])
#cap[*Table 2.* Numerical precision illustrates model separation only. These differences do not establish experimental distinguishability.]
== Tests and limits
An independent calculation used 80-digit decimal bisection and adaptive full-line quadrature. The optional backend used a refined energy grid. Tests check median rates and widths to relative tolerance 10⁻¹¹, both sides of each root, input preservation, masks, alignment and equilibrium symmetry. The log variables are synthetic perturbations. Neither Task 13 transmission nor an inverse-length parameter enters the rate equation.
#note[Standalone 632 passed with 20 optional skips. Integrated 652 passed. Both retain three historical expected failures. Run python -m benchmarks.oracle13d, then benchmarks.crossing13d with the optional backend available, followed by python -m pytest -q and python -m benchmarks.report13d with Typst. The next control should vary the redox offset independently.]
