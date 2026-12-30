#include "style11.typ"
#set document(title:"Q-CoRe | Branch coalescence")
#tag[TASK 13G   /   SYNTHETIC INVERSION]
= Two roots at the rounded peak
#note[*QC-029.* The optional solver merges two distinct widths at the rounded maximum. One binary64 step higher, it accepts a conductance above the exact ceiling. Both findings reflect sensitivity to numerical conventions. No experimental signal was assessed.]
== Derivation
At fixed known width $a=0.24$ eV and detuning $Delta=0.35$ eV, take the supplied binary64 values as exact. Let $G_0=2 e^2/h$ using SI defining constants and $t=G/G_0$. For unknown width b, define
$ t = (4a b)/(b^2+2a b+q), quad q=a^2+4 Delta^2. $
The derivative has the sign of $q-b^2$. The peak occurs at $b=sqrt(q)$ with $G_* = 2a G_0/(a+sqrt(q))$. For positive G set $m=a(2/t-1)$. The two positive solutions exist for $m>sqrt(q)$:
$ b_+ = m + sqrt(m^2-q), quad b_- = q/b_+. $
At equality the roots meet. At G = 0 only zero is finite. The independent calculation uses 100 decimal digits before rounding widths. The optional solver operates in binary64 and accepts up to eight machine epsilons of relative excess over its computed transmission ceiling before clipping to that ceiling.
== Boundary evidence
Let P be the nearest binary64 conductance to the peak, 3.7949837044230124 × 10⁻⁵ S. One step is the spacing at P.
#table(columns:(1fr,1.5fr,1.5fr,1.5fr),[Signal],[Reference low],[Reference high],[Solver],
[P],[0.739999991],[0.740000009],[0.74 twice],
[P + 1 step],[Absent],[Absent],[0.74 twice],
[P + 16 steps],[Absent],[Absent],[Rejected])
#cap[Table 1. Widths in eV. At P the relative low-root error is about 1.22 × 10⁻⁸. Forward agreement within two parts in 10¹⁵ and a correct root product do not resolve the split.]
A decreasing derivative near the peak amplifies rounding in the inverse. Report boundary ambiguity separately from admissibility. A diagnostic high-precision fallback warrants testing before any production decision. Neither algebraic branch identifies an electrode.

#start("02   /   REPLAY AND LIMITS","What the checks establish")
== Synthetic input and adapter
Store a two-row CSV in siemens with seventeen significant digits. Verify an exact binary64 round trip. The first row contains −P, zero, $10^(-12) P$, half P and $(1-10^(-8))P$. The second contains the predecessor of P, P, its successor, P plus sixteen steps and $(1+10^(-8))P$. Select all pixels. Run each branch with reorganization energy 0.60 eV, 300 K, unit transfer scale and zero redox offset. These last parameters are fixed kinetic controls. They do not enter the inversion formula.

The adapter rejects negative conductance and the two largest inputs. The small branch alone returns a finite width at zero. The low, half-peak and near-peak positive controls agree with the reference within relative tolerance $10^(-11)$ for both widths. At the predecessor of P the small width already differs by about $6.79 times 10^(-10)$ in relative terms. The rounding band is a numerical convention, without an associated measurement uncertainty.

== Validation and negative evidence
The two strict comparisons failed when run without expected-failure handling. Both remain explicit tests. A future unexpected pass requires review. Standalone 638 passed, 28 skipped and three historical expected failures. Integrated 664 passed with five expected failures including the two above.
#note[*QC-028 remains open.* A previous integrated run crashed during garbage collection. A separate reviewer repeated the first 85 tests in six fresh processes with hash seeds 0 through 5. All 510 executions passed. The prefix omitted later imports and disabled the cache provider, so these trials do not establish full-suite stability.]
== Reproduction
Use the project Python environment. For integrated runs make the optional backend importable in read-only mode, disable bytecode writes and set OPENBLAS_NUM_THREADS to one.
#raw("python -m benchmarks.oracle13g\npython -m benchmarks.peak13g\npython -m pytest -q --runxfail tests/test_peak13g.py\npython -m pytest -q",block:true)
See #raw("results/task_13G/inversion.json") for exact hexadecimal conductances and paired comparisons. The strict run intentionally exposes both deviations. No production or external code changed. Next verify a local diagnostic across multiple unit representations and detunings.
