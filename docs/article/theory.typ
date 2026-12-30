#let theory = [
== Stability of target sets

At a matched map position, let $w_(s,r)$ be the normalized entry weight of residue $r$ in scenario $s$. Let $W(r)$ contain every target at the smallest finite hop distance, or the empty set if all are unreachable. With four targets there are 16 distinct outcomes $S$, including the empty set. We compute
$ p_s(S) = sum_(r:W(r)=S) w_(s,r), quad C = sum_S min_s p_s(S). $
This aggregation preserves each tie intact. For a fixed assignment map the triangle inequality bounds the total variation between two aggregated distributions by that between the original distributions. Changing the graph can change the assignment map, so this bound does not carry over automatically.

The largest pairwise total variation is
$ D = max_(s,t) 1/2 sum_S abs(p_s(S)-p_t(S)). $
The overlap of any pair equals one minus its total variation, since $2 min(x,y)=x+y-abs(x-y)$. The componentwise minimum over all scenarios cannot exceed any pairwise minimum. Hence $C+D <= 1$, with equality for two scenarios. Three distributions each splitting their mass equally over a different pair among three outcomes can have $C=0$ and $D=1/2$. This distinction motivates reporting both statistics on the same complete positions. A missing observation carries no distribution. A fully observed but unreachable entry contributes to the empty set.

]
#let transport = [
== Attenuation and flux

An area element $A_j$ can receive the geometric weight $A_j exp(-beta d_j)$ for probe clearance $d_j$ in nm and an assumed $beta$ in inverse nm. Normalizing by the total weight discards its absolute magnitude. A separate one-dimensional calculation illustrates why a fitted decay coefficient alone would still leave the transmission uncertain.

For incident kinetic energy $E>0$ and barrier excess $U=V-E>0$, the stationary wave equation inside a rectangular barrier is $psi''=kappa^2 psi$, where $kappa=sqrt(2m U)/ℏ$. Use consistent units, for example joules, kilograms and metres. The decaying amplitude over thickness $L$ gives the squared factor $exp(-2 kappa L)$. Matching both exponential solutions and their derivatives to identical leads at equal mass gives a flux transmission probability
$ cal(T) = (1 + ((E+U)^2)/(4 E U) sinh^2(kappa L))^(-1). $
In the thick limit its leading prefactor multiplying the squared factor is $16 E U/(E+U)^2$. At $E=U$ this prefactor is four. This benchmark supplies no molecular barrier height or calibration of geometric clearance.

== Conductance inversion and identifiability

In a spin-degenerate, single-channel Landauer description \[5\], assume zero temperature, linear response and one Lorentzian level \[8\] with positive known width $a$, unknown width $b >= 0$ and detuning $Delta$. In common energy units,
$ t = G/G_0 = (4 a b)/(b^2+2 a b+q), quad q=a^2+4 Delta^2, quad G_0=2 e^2/h. $
Here $e$ is the elementary charge and $h$ is Planck's constant in joule seconds for $G_0$ in siemens. Finite-bias $I/V$ need not equal the zero-bias derivative. The derivative of $t$ with respect to $b$ has the sign of $q-b^2$. The maximum is $t_* = 2 a/(a+sqrt(q))$. For $0<t<=t_*$ set $m=a(2/t-1)$. The quadratic $b^2-2m b+q=0$ gives
$ b_+ = m+sqrt(m^2-q), quad b_- = q/b_+. $
The product form avoids cancellation for the smaller root. Only zero width is finite at $t=0$. No nonnegative solution exists above the ceiling. At the maximum the roots coincide and the inverse becomes ill-conditioned. The optional numerical solver allows a narrow roundoff band, so strict represented-input support is checked separately. A signal interval can imply two disconnected width ranges. Relative order reverses between branches at fixed $a$ and $Delta$.

]
#let kinetics = [
== Conditional electron-transfer rates

For weak electronic coupling $J$, classical Gaussian nuclear fluctuations and equal curvature of the free-energy surfaces, write $u=k_B T$ and $lambda>0$ for thermal and reorganization energies. The discrete nonadiabatic Marcus expression \[6\] uses final minus initial free energy $Delta G$,
$ k = (2 pi)/ℏ abs(J)^2 (exp(-(lambda+Delta G)^2/(4 lambda u)))/(sqrt(4 pi lambda u)). $
With energies in eV and $ℏ$ in eV seconds the rate has units of inverse seconds. Neither a hop count nor a fitted decay length supplies $J$ or $lambda$.

A separate electrode-continuum scenario \[7\] uses the optional kinetic backend. Take energy $E$ and redox offset $d$ relative to the same electrode chemical potential. Distinguish $d$ from the elastic detuning $Delta$. Set $f(E)=1/(1+exp(E/u))$ and
$ P_±(E)=exp(-(E-d ∓ lambda)^2/(4 lambda u))/sqrt(4 pi lambda u). $
For a common constant transfer width $Gamma$ the directional rates are
$ k_"red"=Gamma/ℏ integral_(-infinity)^infinity f(E) P_+(E) dif E, quad
k_"ox"=Gamma/ℏ integral_(-infinity)^infinity (1-f(E)) P_-(E) dif E. $
Taking $Gamma$ proportional to an inferred elastic width requires a separate dimensionless scale and a recorded branch. The Fermi odds give $exp(-E/u)$ and the Gaussian ratio gives $exp((E-d)/u)$. Their product is independent of energy. Thus $ln(k_"red"/k_"ox")=-d/u$ for positive rates. A common normalization or truncation error can preserve this identity, motivating independent integration of each factor. Net current additionally requires state populations and a kinetic model for the contacts.
]
