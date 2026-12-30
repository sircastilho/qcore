#include "style11.typ"
#set document(title:"Q-CoRe | Conductance support across units")
#tag[TASK 13H   /   SYNTHETIC DIAGNOSTIC]
= Where did the boundary move?
#note[*Two separate numerical effects.* In two cases the conversion from microsiemens to siemens moved a sample from outside to inside strict support. In 160 cases the solver accepted a represented SI input above the exact ceiling. These are counts on a deliberately concentrated stress grid.]
== Three decisions per input
Let a be the known contact width (0.24 eV), b the unknown width, D the detuning and $G_0=2 e^2/h$ from SI defining constants. For linear conductance g, solve
$ g b^2 + 2 a (g-2 G_0)b + g(a^2+4 D^2)=0. $
For positive g the product of the roots is positive. A nonnegative discriminant and negative linear coefficient therefore establish positive real roots. An independent reviewer checked this with exact rational arithmetic. A separate 100-digit calculation compared conductances with
$ g_* = 2 a G_0/(a+sqrt(a^2+4 D^2)). $
First interpret each represented source number with exact decimal unit scaling. Then check the actual rounded binary64 SI input. Finally inspect the optional solver's admissibility mask on both branches. Both strict methods agreed at both stages on every input. The solver allows roundoff at its transmission ceiling.
#table(columns:(1fr,1fr,1fr,1fr,1fr),[Unit],[Samples],[Scale flips],[Excess accepted],[Interior merges],
[S],[204],[0],[56],[6],
[µS],[204],[2],[54],[4],
[nS],[204],[0],[50],[6])
#cap[Table 1. A flip changes strict support during scaling. Excess is measured against the represented SI input. Merges are equal computed widths for a strictly interior SI signal. Categories can overlap. Each signal is counted once across both branches.]
The two flips occurred at 0.10 and 1.00 eV detuning at the nearest source-unit representation of the peak. Of 612 rounded SI inputs, 299 were supported and accepted, 160 were outside and accepted, and 153 were outside and rejected. These counts cannot estimate a failure probability in measured data.

#start("02   /   REPRODUCTION","Preserve the original units")
== Benchmark definition
For each detuning 0, 0.01, 0.10, 0.35, 1.00 and −0.35 eV, independently round the conductance maximum to the nearest binary64 number in each source unit. Sample offsets −16 through +17 in units of local binary64 spacing. The two signs of 0.35 eV are a symmetry control. These are separate discretizations of the same theoretical boundary. They are not repeated measurements.

Write each grid to a temporary two-row CSV using 17 significant digits. Confirm exact round trip through the map loader. Select every sample. Check the backend conductance array against the represented source times the binary64 unit multiplier. Hold temperature at 300 K, reorganization energy at 0.60 eV, redox offset at zero and transfer scale at one. Those controls do not enter the support equation.

== Proposed use
Keep the source magnitude, its unit, the SI value and the solver decision together. Flag support changes and loss of root separation for review. A physical decision needs independent measurement resolution and contact parameters. The numerical roundoff band provides neither. No production policy or physical branch changed.

== Replay and limitations
#raw("python -m benchmarks.oracle13h\npython -m benchmarks.support13h\npython -m pytest -q tests/test_support13h.py\npython -m pytest -q",block:true)
The adapter requires the optional backend. Run from the project root with bytecode disabled and one OpenBLAS thread. The diagnostic stores hexadecimal floats and flags in #raw("results/task_13H/support.json"). Standalone 641 passed, 31 skipped and three historical expected failures. Integrated 670 passed with five expected failures including two strict ceiling checks.

QC-029 remains open for solver-boundary reporting. Separately, two fresh full-suite runs before adding these six tests used hash seeds 0 and 1 with the pytest cache provider disabled. Each had 664 passes and five expected failures. Neither reproduced the earlier QC-028 interpreter crash. Its cause remains unknown.
