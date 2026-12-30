#include "style11.typ"
#set document(title:"Q-CoRe | Shared gain and apparent reversals")
#tag[TASK 13K   /   SYNTHETIC GAIN CONTROLS]
= How separate gains can introduce a reversal
#note[*A common positive gain preserves signal order.* With nominal signals 0.5 and 0.625, independent gains from 0.75 to 1.25 admit either order and a tie. The same gain applied to both signals always leaves A below B. Branch choice remains a separate ambiguity.]
#image("figures/task_13K/gains.pdf",width:100%)
#cap[*Figure 1.* Green segments show possible signal pairs under a common gain. Blue rectangles allow separate gains. Left, overlapping marginal ranges. Right, gains from 1 to 2 with a physical ceiling at one. Only separate gains reach the joint peak. Dashed lines mark signal equality.]
== Joint support
Use the normalized 13I model, with known width 0.24 eV and detuning 0.35 eV. The normalized signal increases with unknown width up to 0.74 eV and decreases thereafter. For nominal nonnegative signals a and b, a shared gain g in a positive band $[L,H]$ is feasible when
$ L <= g <= min(H,1/max(a,b)). $
Omit the reciprocal bound when both signals vanish. At zero only the small branch has a finite solution. Separate gains impose each ceiling individually. With common branch labels, compare the scaled signals directly for the small branch and reverse the order for the large branch. Mixed branches can tie only at the joint peak.

#start("02   /   VALIDATION","A joint constraint removes impossible outcomes")
For positive g the sign of $g(a-b)$ is fixed. Separate gains permit a sign change when their scaled bands overlap in a nontrivial interval. The shared feasible set lies inside the separate one. Thus allowing separate gains can add outcomes but cannot eliminate an existing one. For a common positive rate multiplier the width ordering also determines the conditional rate ordering.

#table(columns:(1fr,1fr,1fr,1fr),[Nominal A, B],[Gain band],[Shared, small],[Separate, small],
[0.5, 0.625],[0.75–1.25],[<],[<, =, >],
[0.5, 0.5],[0.75–1.25],[=],[<, =, >],
[0.5, 0.75],[1–2],[<],[<, =, >],
[0, 0.5],[1–2],[<],[<],
[0.5, 1.25],[1–2],[Absent],[Absent],
[0.25, 0.5],[1–1],[<],[<])
#cap[Table 1. A compared with B on the small branch. Across these six cases and four branch pairings, eight of 24 comparison sets enlarged under separate gains. Counts reflect test design.]
== Independent checks
A reviewer enumerated dyadic gains for seven nominal signals, five gain bands, four branch pairs and two policies. All 1,960 comparisons agreed. Exact rational arithmetic on represented inputs also detects products just above one that round to one in binary64. For example the represented 0.1 times ten exceeds one before rounding. The diagnostic does not substitute a tolerance or calibrate an instrument.

== Replay
#raw("python -m benchmarks.gain13k\nMPLBACKEND=Agg python -m benchmarks.plot13k\npython -m pytest -q",block:true)
See #raw("results/task_13K/gain.json"). Standalone 684 passed, 31 skipped and three expected failures. Integrated 713 passed with five expected failures. No production changes. The examples cannot establish real calibration errors, measured rates or molecular pathways.
