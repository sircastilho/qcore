#include "style11.typ"
#set document(title:"Q-CoRe | Axial calibration and apparent attenuation")
#tag[TASK 13B   /   SYNTHETIC DISTANCE SCANS]
= How precisely can a slope be measured?
#note[*Shared calibration error survives averaging within a scan.* For a synthetic coefficient of 10 inverse nm, a two-point ±5% error in the reported axial step gives a slope standard deviation of 0.5013 inverse nm even with noiseless data.]
#image("figures/task_13B/uncertainty.pdf",width:100%)
#cap[*Figure 1.* Analytical standard deviations (lines) and 30,000 simulated scans per condition (crosses). The true axial step is 0.025 nm, so increasing sample count also increases the scan span. The panels separate known and uncertain displacement calibration. These are assumed error models.]
== Design
At position $x_i=i s$ observe a dimensionless log signal $y_i=1-beta x_i+epsilon_i$. The true step $s$ is axial displacement. It differs from lateral sampling pitch and voltage spacing. The log noise has standard deviation 0.05 and covariance $Sigma_(i j)=0.05^2 rho^abs(i-j)$. Generate stationary Gaussian sequences recursively with innovation scale $0.05 sqrt(1-rho^2)$, including a common-offset control at $rho=1$.
With an intercept, the negative ordinary least-squares slope is $hat(beta)=sum_i w_i y_i$, where
$ w_i=-(x_i-bar(x))/sum_j (x_j-bar(x))^2, quad V=w^T Sigma w. $
An independent rational calculation gives $V=1/15$ for nine independent observations. A common additive log offset cancels because the weights sum to zero. Correlation at intermediate strength need not cancel. No logarithm of zero or a negative signal is taken. Such samples are rejected rather than silently replaced by an arbitrary floor.

#start("02   /   DISTANCE DESIGN","More samples or a longer scan?")
Let the reported step be $C s$, with C equally likely to be 0.95 or 1.05 independently of the noise and fixed over each scan. The reported coefficient is $hat(beta)/C$. Therefore
$ E[hat(beta)/C]=beta E[1/C], quad V_"reported"=V E[1/C^2]+beta^2 "Var"(1/C). $
The predicted mean is 10.02506 inverse nm. These moments refer to a population of scans with different scale factors. Repeating scans with a single unchanged calibration cannot remove its systematic error.
#tab((1fr,1fr,1fr,1fr,1fr),hd[Samples],hd[Span / nm],hd[ρ = 0],hd[ρ = 0.8],hd[ρ = 0.8 + scale],
[9],[0.20],[0.2582],[0.3418],[0.6074],
[17],[0.40],[0.0990],[0.1860],[0.5349],
[33],[0.80],[0.0366],[0.0867],[0.5088])
#cap[*Table 1.* Predicted slope standard deviations in inverse nm. The first two noise columns use known step size. The last includes the shared scale error.]
#image("figures/task_13B/span.pdf",width:100%)
#cap[*Figure 2.* Left, fixed span of 0.20 nm. The correlated case preserves a physical correlation length of about 0.112 nm as sampling changes. Right, moving a 0.10 nm window across exact transmission curves. Dashed lines are the bare exponential slopes.]
== Fixed-span control
Set $ell=-0.025/ln(0.8)$ nm and covariance proportional to $exp(-abs(x_i-x_j)/ell)$. From 9 to 129 samples over the same 0.20 nm, independent-noise slope SD falls from 0.2582 to 0.0757. Correlated-noise SD rises from 0.3418 to 0.3658 for this ordinary least-squares estimator. The denser grid samples the same correlated field. This result does not establish a universal optimum or the performance of a covariance-aware fit.

#start("03   /   MODEL CURVATURE","Apparent decay depends on the window")
For identical leads and a constant-mass single barrier, let q be the ratio of barrier excess to incident energy, with the latter fixed at 1 eV. Use the Task 13 coefficient $kappa=5.123167 sqrt(q)$ per nm. The exact model and local log-slope magnitude are
$ F=(1+q)^2/(4q), quad T=1/(1+F sinh^2(kappa d)), $
$ -frac(dif ln T, dif d)= kappa F sinh(2 kappa d)/(1+F sinh^2(kappa d)). $
Use 21 samples spaced 0.005 nm in each window and fit a free intercept. The noiseless results below expose curvature even at perfect calibration.
#tab((1.2fr,1fr,1fr,1fr),hd[Window / nm],hd[1 eV excess],hd[4 eV excess],hd[1 eV log RMS],
[0.0–0.1],[2.5347],[12.4298],[0.01994],
[0.9–1.0],[10.2451],[20.4927],[0.0000052],
[Bare slope],[10.2463],[20.4927],[0])
#cap[*Table 2.* Slopes in inverse nm. The bare exponential has no curvature. A fitted coefficient is conditional on window choice even before noise enters.]
An initial test incorrectly expected the local slope to exceed the asymptote for q = 4. Subtracting the asymptote shows that overshoot requires $F(1-exp(-2 kappa d))>2$. For q = 4, F is 25/16, so the test became a negative control. A q = 9 stress case yields a fitted 30.9457 versus 30.7390 per nm from 0.1 to 0.2 nm.
== Reproduction
Run these modules separately using the prefix #raw("python -m benchmarks.") in the project environment. Compilation requires the Typst binding.
```
oracle13b   calibration13b   curvature13b   span13b   report13b
```
The independent rational oracle checked nine noise cases. The separate curvature benchmark cross-checked the scaled transfer solver against the closed form. Seed 1313 controls the 270,000 simulated scans. Sample variance tolerance is 4% relative and mean tolerance is six Monte Carlo standard errors. These checks are numerical controls, not confidence intervals from experimental data.
#note[Run python -m pytest -q. Standalone 611 passed with 17 optional skips. Integrated 628 passed. Both retain three historical expected failures. No experimental calibration or production change. Next compare covariance-aware fits and verify uncertainty coverage when the assumed noise model is wrong.]
