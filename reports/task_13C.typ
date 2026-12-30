#include "style11.typ"
#set document(title:"Q-CoRe | Interval coverage under correlated noise")
#tag[TASK 13C   /   SYNTHETIC UNCERTAINTY AUDIT]
= When does a 95% interval cover the truth?
#note[*Result.* At true adjacent correlation 0.8 and correct axial calibration, treating noise as independent reduces free-intercept coverage to 70.32%. Correctly specified generalized least squares restores 95%. Even then a 5% axial scale error reduces coverage to 16.49%.]
#image("figures/task_13C/coverage.pdf",width:100%)
#cap[*Figure 1.* Coverage of the synthetic inverse length 10 per nm. Lines use analytical Gaussian probabilities and dots show simulations. Each fit assumes the reported displacement is correct. Dashed lines show nominal coverage. True log intercept is 1 and correlation is 0.8.]
== Test design
Use 17 positions spaced 0.025 nm apart along the axial coordinate. The 0.40 nm span is fixed. Simulate log observations $y_i=1-10 x_i+epsilon_i$ with zero-mean Gaussian noise and covariance $Sigma_(i j)=0.05^2 rho^abs(i-j)$. The true adjacent correlation is 0, 0.8 or 1. Use a common reported-to-true step ratio $C$ of 0.95, 1 or 1.05 for the whole scan.
Fit by whitening the design and observations with the assumed Cholesky factor and applying QR. Use columns 1 and $-x$ for an estimated intercept. For a fixed intercept subtract it first and keep only $-x$. At unit scale let $w$ be the linear weights estimating the positive decay coefficient. Model-based and actual variances are respectively
$ s^2=w^T Sigma_"assumed" w, quad v=w^T Sigma_"true" w. $
Ordinary least squares corresponds to assumed zero correlation. Variances are treated as known. These intervals do not estimate noise from residuals.

#start("02   /   COVERAGE AND VALIDATION","Separating calibration from noise")
With fixed intercept $a$, the normalized slope estimate has bias $b=(10+(1-a) sum_i w_i)/C-10$. The intercept term vanishes in the free fit. Standard deviation is $sqrt(v)/C$. For a symmetric interval with half-width $h=1.959964 s/C$, coverage is the Gaussian probability that the estimation error lies between $-h$ and $h$. When v vanishes use the deterministic inclusion test.
#tab((1fr,1.1fr,1fr,1fr,1fr),hd[Assumed ρ],hd[Intercept],hd[Reported SD],hd[Actual SD],hd[Coverage],
[0],[Free],[0.0990],[0.1860],[70.32%],
[0],[1],[0.0517],[0.1249],[58.29%],
[0],[0.95],[0.0517],[0.1249],[24.80%],
[0.8],[Free],[0.1704],[0.1704],[95.00%],
[0.8],[1],[0.1126],[0.1126],[95.00%],
[0.8],[0.95],[0.1126],[0.1126],[76.02%])
#cap[*Table 1.* Correct axial scale, true correlation 0.8. Standard deviations are in inverse nm. A false intercept biases the result even when variance estimates agree.]
== Common offset and residual jitter
At correlation one all errors are the same offset. The covariance is singular. Adjacent differences identify the slope exactly only with known step and an exactly linear signal. Reject contrasts incompatible with this model. A common log offset leaves the intercept uncertain. Adding independent log jitter of SD 0.05 gives a free-slope SD of 0.0990 per nm. Adding an independent, equally likely shared scale error of ±5% raises this to 0.5110 per nm. The reciprocal scale gives a mean of 10.02506 per nm and a bias of +0.02506 per nm despite the symmetric error.
== Checks and reproduction
An independent rational tridiagonal-precision calculation checked all 12 weight and variance combinations. Seed 13130 generated 50,000 scans per true correlation, reused across 54 scenarios. The largest absolute coverage deviation was 0.002554. A separate mixed control used 30,000 scans with seed 13031. A bounded-scale envelope is retained as a sensitivity diagnostic. It cannot repair an incorrect intercept or covariance.
Run each module with the prefix #raw("python -m benchmarks.") in the project environment. The report requires the Typst binding.
```
oracle13c  common13c  coverage13c  mixed13c  report13c
```
#note[Run python -m pytest -q. Standalone 626 passed and 17 optional checks skipped. Integrated 643 passed. Both retain three historical expected failures. Synthetic assessment only. No calibrated instrument or experimental transport result follows.]
