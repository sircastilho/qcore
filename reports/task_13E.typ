#include "style11.typ"
#set document(title:"Q-CoRe | Thermal balance under a redox offset")
#tag[TASK 13E   /   SYNTHETIC KINETICS]
= Which direction does an offset favor?
#note[*Positive offsets suppress reduction.* At +0.4 eV and 200 K, the small branch gives 0.973 per second for reduction and 1.1685 × 10¹⁰ per second for oxidation. Changing the sign exchanges the rates. These are conditional model values on a synthetic pixel.]
#image("figures/task_13E/balance.pdf",width:100%)
#cap[*Figure 1.* Small inversion branch. Solid lines with markers show reduction, dashed lines show oxidation. Right, numerical residual of the log ratio relative to thermal balance. Lines connect discrete scenarios. No scan or physical temperature series was fitted.]
== Why the ratio is constrained
Measure energy E and redox offset d relative to the same chemical potential in eV. Set $u=k_B T$, $f(E)=1/(1+exp(E/u))$ and define normalized nuclear factors
$ p_±(E) = exp(-(E-d ∓ lambda)^2/(4 lambda u))/sqrt(4 pi lambda u). $
For a common constant transfer width b and unit transfer scale, integrate over the full energy line:
$ k_"red"=b/ℏ integral f p_+ dif E, quad k_"ox"=b/ℏ integral (1-f) p_- dif E. $
The Fermi odds give $exp(-E/u)$ and the Gaussian ratio gives $exp((E-d)/u)$. Their product is independent of E, so $ln(k_"red"/k_"ox")+d/u=0$. Energy reflection exchanges the two integrals when d changes sign. At zero offset both rates coincide.

#start("02   /   INDEPENDENT CHECK","A ratio can conceal a shared error")
Even a truncated grid can preserve the pointwise ratio. We therefore checked each dimensionless integral separately against an independent adaptive calculation. The identity alone cannot select the conductance branch, reorganization energy or absolute prefactor.

== Design and evidence
From the synthetic 07E array with rows (12, 18) and (−1, 0) nS select only 12 nS. Use 0.24 eV known width, 0.35 eV detuning and 0.60 eV reorganization energy. Both positive solutions b of $G/G_0=a b/(Delta^2+(a+b)^2/4)$ are tested, where a denotes the known width, $Delta$ the detuning and $G_0=2e^2/h$. The large branch is an algebraic control. Neither branch has been calibrated here.

Cross 200, 300 and 400 K with 0, ±0.1, ±0.2 and ±0.4 eV. The existing adapter uses a symmetric interval reaching ten Gaussian standard deviations beyond the outer center. It halves the pitch from at most one quarter of the smaller thermal or Gaussian energy scale. An independent reviewer integrated the two half-lines with adaptive quadrature and evaluated vacancies directly. A separate reviewer challenged common-factor cancellation.

#table(columns:(3fr,1fr,1fr),[Check],[Maximum],[Test limit],
[Absolute log residual, 42 adapter cases],[5.78e−15],[1e−12],
[Relative error, 84 normalized rates],[3.67e−15],[1e−11],
[Absolute log residual, 21 oracle cases],[7.11e−15],[1e−12])
#cap[Table 1. Upper bounds rounded outward. Each adapter rate is multiplied by reduced Planck's constant and divided by its own inferred width. This isolates integration and does not independently verify width inversion.]
At 5 K and +0.4 eV the log ratio is about −928. The adapter rejects the unresolved tail. No zero rate is substituted. Directional factors do not establish state populations, net current or a conducting molecular route.

== Reproduction and decision
Run #raw("python -m benchmarks.oracle13e") then #raw("python -m benchmarks.balance13e") with the optional backend importable, followed by #raw("python -m pytest -q"). See #raw("results/task_13E/balance.json") for paired values. Standalone 635 passed, 23 skipped. Integrated 658 passed. Both retained three historical expected failures.

Internal synthetic checks support testing heterogeneous reorganization energies next. No production modification or experimental inference.
