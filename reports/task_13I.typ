#include "style11.typ"
#set document(title:"Q-CoRe | Interval inversion")
#tag[TASK 13I   /   SYNTHETIC SUPPORT SETS]
= One input band can give two width ranges
#note[*A single envelope can contain forbidden widths.* At 40–60% of peak conductance the admissible widths occupy 0.128–0.213 eV and 2.574–4.292 eV, rounded. The intervening gap includes the maximum-conductance width.]
#image("figures/task_13I/sets.pdf",width:100%)
#cap[*Figure 1.* Gray curve, normalized linear conductance. Orange, synthetic input band. Blue and green, respective preimages on increasing and decreasing branches. Left, logarithmic width axis. Right, linear zoom near the peak where the two sets meet. The part above one has no solution.]
== Conditional model
Fix exact decimal tip width $a=0.24$ eV and detuning $D=0.35$ eV. This idealized control differs from the binary64 parameters audited in 13G–H. Set $p=sqrt(a^2+4 D^2)=0.74$ eV. Divide the linear conductance at unknown width b by its maximum:
$ u(b) = (2(a+p)b)/(b^2+2a b+p^2). $
The derivative has the sign of $p^2-b^2$. For positive u up to one define $h=(a+p)(1-u)/u$. The roots are
$ b_+ = p+h+sqrt(h(2p+h)), quad b_- = p^2/b_+. $
This avoids subtracting nearly equal roots in the small-width formula. For a closed band, retain flags for unsupported inputs below zero and above one. Intersect the input with the physical support before inversion. Reverse endpoint order on the decreasing branch. An empty intersection gives no widths.

#start("02   /   LIMITS AND CHECKS","Do not replace an unbounded ray with a cutoff")
At exactly zero conductance only zero width is finite. A band reaching zero and including positive values allows arbitrarily large widths. If the band reaches one, both branches include p. This is one common solution.
#table(columns:(1fr,1.3fr,1.3fr),[Input band],[Small width, eV],[Large width, eV],
[−0.1 to 0.25],[0 to 0.075170],[7.284830 and above],
[0.9999 to 1.01],[0.728054 to 0.74],[0.74 to 0.752142],
[1 to 1],[0.74],[0.74],
[1.01 to 1.1],[Absent],[Absent])
#cap[Table 1. Selected synthetic intervals. Negative input and excess over the ceiling remain flagged. Decimal results are rounded for display.]
== Sensitivity at the maximum
The span between the two roots at $u=1-epsilon$ is $2 sqrt(h(2p+h))$. Dividing by $sqrt(epsilon)$ gives a limit of $2 sqrt(2p(a+p))$ in eV as the deficit vanishes. Consequently a hundredfold reduction in a small deficit narrows this span by about tenfold. The test includes the predecessor of one in binary64.

== Independent review
A separate reviewer evaluated the forward equation with rational widths over 13 intervals, checking each branch on 368 samples per interval including repeated controls. All 9,568 membership checks passed. The inverse uses 100 decimal digits internally with binary64 endpoints. These are numerical estimates, without certified outward rounding. Unrepresentable finite bounds raise an error. No physical error bars, kinetic rates or branch preferences are inferred.

== Reproduction
#raw("python -m benchmarks.interval13i\nMPLBACKEND=Agg python -m benchmarks.plot13i\npython -m pytest -q",block:true)
The first command writes eleven cases to #raw("results/task_13I/intervals.json"). Standalone 660 passed, 31 skipped and three expected failures. Integrated 689 passed with five expected failures. A separate pre-stage integrated trial with the debug allocator passed 670 tests with five expected failures. The QC-028 crash remains unexplained. QC-029 is unchanged. No production changes.
