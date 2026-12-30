#include "style11.typ"
#set document(title:"Q-CoRe | Heterogeneous energy grids")
#tag[TASK 13F   /   SYNTHETIC PIXEL CONTROL]
= Does one pixel change its neighbors?
#note[*Within this test, only the numerical work changes appreciably.* Sharing one energy grid changed directional rates by at most $3.34 times 10^(-16)$ in relative terms compared with isolated calculations. The most demanding pitch control increased the grid from 3,293 to 26,453 nodes.]

== Controlled comparison
Four synthetic pixels each have 12 nS linear conductance. Keep the first three in row order. Fix temperature at 300 K, detuning at 0.35 eV, known width at 0.24 eV, redox offset d at +0.10 eV relative to the chemical potential and transfer scale at one. Vary reorganization energy $lambda$ only. Solve both width branches b. Each isolated run selects one pixel and supplies its own scalar $lambda$.

#table(columns:(1fr,1fr,1fr,1fr,1fr),[Energy (eV)],[Solo nodes],[Joint nodes],[Reduction],[Oxidation],
[0.02],[277],[3293],[2.593 × 10⁹],[1.241 × 10¹¹],
[0.60],[1525],[3293],[8.602 × 10⁶],[4.116 × 10⁸],
[2.00],[3293],[3293],[7.222],[345.6])
#cap[Table 1. Small-branch rates in inverse seconds. Node counts describe the refined energy mesh, shared by both branches. Each number is a conditional synthetic result.]

== Mesh and independent reference
For thermal energy $u=k_B T$ and $sigma=sqrt(2 lambda u)$ the adapter uses half-span $abs(d)+lambda_"max"+10 sigma_"max"$ and initial pitch at most $min(u,sigma_"min")/4$ before halving it. Only active pixels set the extrema. An independent reviewer instead used a standard normal variable Z and sign s equal to +1 for reduction or −1 for oxidation:
$ E_s=d+s lambda+sigma Z, quad k_s ℏ/b = bb(E)[1/(1+exp(s E_s/u))]. $
Adaptive integration between −12 and +12 standard deviations omits at most $3.56 times 10^(-33)$ absolute probability. Across twelve normalized factors the maximum relative discrepancy was below $2.89 times 10^(-15)$. This check isolates integration from width inference.

== Stress tests and limits
Changing the excluded fourth energy from $10^(-15)$ to 0.6 eV left rates identical. Activating the extreme value triggered the grid budget guard. Reducing the first energy to 0.0002 eV tightened the pitch. The other rates remained within relative tolerance $10^(-11)$. These stress inputs carry no physical assignment. No branch or material parameter was inferred.

== Replay and review
Run #raw("python -m benchmarks.grid13f") with the optional backend and #raw("python -m pytest -q") from the project root. See #raw("results/task_13F/comparison.json"). Standalone 637 passed, 25 skipped. Integrated Python 3.14.11 crashed during garbage collection in a contact test (QC-028). Three isolated repeats passed. Full retry 662 passed. Both completed suites retained three expected failures. Crash cause unresolved. No production changes. Next review inversion near the conductance maximum.
