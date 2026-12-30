#import "narrative.typ": introduction, structural, projection, discussion
#import "theory.typ": theory, transport, kinetics
#let first = "Daniel Castilho de Oliveira Neto"
#let advisor = "Filipe Camargo Dalmatti Alves Lima"
#set document(title:"Q-CoRe: spatial partitioning and structural route uncertainty in redox enzymes",author:(first,advisor),date:none)
#let navy=rgb("#16374a")
#let teal=rgb("#007961")
#let sans="Liberation Sans"
#let tag(body)=text(font:sans,weight:"bold",fill:teal,size:9pt,body)
#set page(paper:"a4",margin:(x:18mm,y:20mm),
header:[#tag[Q-CoRe    /    KonoLab] #h(1fr) #text(font:sans,size:8pt)[SOFTWARE METHODS    ·    RESEARCH DRAFT]
#line(length:100%,stroke:0.6pt+teal)],
footer:[#line(length:100%,stroke:0.4pt+rgb("#afc3c9"))
#text(font:sans,size:8pt)[#first  ·  #advisor] #h(1fr) #context counter(page).display("1 / 1",both:true)])
#set text(font:"Libertinus Serif",size:10.35pt,fill:navy,lang:"en")
#set par(justify:true,leading:.47em)
#set block(spacing:6pt)
#show heading: set text(font:sans,fill:navy)
#show heading.where(level:1): set text(size:19pt)
#show heading.where(level:2): set text(size:12pt,fill:teal)
#let caption(body)=block[#set par(justify:false)
#text(size:9.4pt,font:sans,body)]
#let start(num,title)={pagebreak();tag(num);heading(level:1,title)}
#let fig(num,body)=[#align(center,image("plots/fig"+str(num)+".pdf",width:if num==1 {80%} else {92%}))
#caption[*Figure #(num).* #body]]
#text(font:sans,size:23pt,weight:"bold")[Q-CoRe: spatial partitioning and structural route uncertainty in redox enzymes]
#v(4pt)
#text(font:sans,size:12pt,weight:"bold")[#first · #advisor]
#caption[First author: #(first). Advisor and scientific lead: #(advisor). KonoLab — Knowledge-Oriented Numerical Observation Laboratory.]
#block(fill:rgb("#edf6f3"),inset:12pt)[
#tag[ABSTRACT] #linebreak() Assigning an STM signal to a residue requires several decisions about orientation, probe geometry and structural connectivity. Q-CoRe records these decisions and preserves alternatives. We describe a Python workflow that separates exclusive atomic partitioning from whole-residue selection, ranks candidate projections, and maps surface entries to sets of nearest metal targets. We evaluated public bilirubin oxidase coordinates and synthetic projections. At 3,638 matched positions, mean structural mass common to all tested scenarios was 91.88% across contact profiles and 58.42% after varying weighting rules and lateral offsets. In a separate synthetic registration, 54 rotation–translation pairs from eight rotations yielded 12 entry nodes. A separate synthetic target had 94.06% overlap with a fit 175.43° from its generating rotation. We derive conditions under which conductance inversion can reverse a proposed ranking. These results quantify sensitivity to analysis choices. Establishing a physical electron-transfer pathway requires independent experimental and electronic evidence.]
#caption[*Keywords*  ·  scanning tunnelling microscopy, structural bioinformatics, bilirubin oxidase, graph paths, uncertainty, electron transfer]
== Introduction
#introduction

== Relation to existing approaches
Protein tunneling pathway methods model how intervening structure affects electronic coupling \[9\]. Here a nonbonded contact adds one graph edge with no electronic penalty assigned. In STM theory a model tip can probe local electronic states \[10\]. Our silhouette measures geometric agreement and contains no such state information. BioAFMviewer simulates tip-dependent AFM topography \[11\]. Our paired search fits a binary projected outline and subsequently compares structural entries, retaining tied metal targets. These methods address different observables. We have not benchmarked comparative experimental accuracy.

#start("01   /   STRUCTURAL METHODS","Spatial and chemical selections")
#structural
#fig(1)[Schematic groups of sites in arbitrary units, independent of deposited residues. Blue and navy distinguish exclusive ownership of six atoms per cell. The point at x = 1 belongs to the right cell. Each expanded selection includes eight atoms because R2 appears in both. The expansion factor is 16/12.]

#start("02   /   MAPPING METHODS","From an image to candidate routes")
#projection
== Implementation
The terminal and paired-review workflows share structural and geometric routines. The paired driver accepts a calibrated numerical raster, a profile and a structure. It records source digests, selection, pose transforms and graph results in local JSON. Users can revisit alternatives in a Tk window. The review view projects the target atom and entry into the calibrated map frame. No network service is required to process local files.

#start("03   /   STRUCTURAL RESULTS","Comparing entire target sets")
#theory
== Fixed-frame study
The 6IQZ v2.2 model 1 benchmark uses 535 amino acids and four copper sites. The comparison maps use heavy-atom contacts up to 4 Å and retain nonbonded contacts. Relative to the selected centroid, 81 by 81 probe positions span ±4 nm at 0.10 nm pitch. We sampled the visible projected surface at 0.01 nm pitch within an aperture of radius 0.35 nm. A flat face, hemisphere, sharp cone and rounded cone define the four profiles. The cone half-angle is 30°. The nonzero tip radii are 0.35 nm.
#fig(2)[Common mass C at 3,638 positions in every panel. Gray excludes 233 of the 3,871 resolved centers lacking at least one required neighbor, plus unresolved positions. Axes are in nm. Synthetic aperture radius 0.35 nm.]
#caption[*Table 1.* Equal-weight position means. The last comparison repeats all 13 conditions at the center and at four axial offsets of 0.10 nm.]
#table(columns:(3fr,1fr,1fr,1fr),[Comparison],[Scenarios],[Mean C],[Mean D],
[Euclidean clearance at contact],[4],[0.91880],[0.08118],
[All weighting conditions],[13],[0.74971],[0.24945],
[Including lateral offsets],[65],[0.58424],[0.41515])
The middle comparison adds vertical weighting at contact and Euclidean weighting after a 0.10 nm lift for every profile, plus one shared area-only control. We used an assumed inverse length of 10 per nm. A prior audit recorded no increase above $10^(-12)$ in 46,452 comparisons (3,871 centers × four profiles × three contrasts), with 31,149 decreases exceeding that threshold. These are archived counts.

#start("04   /   MODEL RESULTS","The ambiguity of a conductance ranking")
#transport
#fig(3)[Left, two inverse sets for 40–60% of peak conductance at a = 0.24 eV and detuning 0.35 eV. Right, nominal normalized signals 0.5 and 0.625 scaled by gains from 0.75 to 1.25. Shared positive gain preserves their signal order. Separate gains permit either order and equality. Both panels normalize by peak conductance. Width order transfers to rates only for a common positive multiplier.]
At equal incident energy and excess of 1 eV and thickness 0.50 nm, the free-electron-mass benchmark gives a matched probability of 0.02355 versus an exponential factor of 0.00596. For the separate inversion control in Figure 3, permissible widths are approximately 0.128–0.213 and 2.574–4.292 eV. A single envelope would incorrectly include the gap.

#start("05   /   KINETIC CONTROLS","Directional rates and numerical validation")
#kinetics
== Independent numerical comparisons
For a synthetic 12 nS signal we tested both branches at 200, 300 and 400 K with offsets of 0, ±0.1, ±0.2 and ±0.4 eV. We fixed the known contact width at 0.24 eV, detuning at 0.35 eV, reorganization energy at 0.60 eV and transfer scale at one. The archived adaptive half-line comparison gave a maximum relative discrepancy of $3.66 times 10^(-15)$ across 84 normalized factors. Independent Gauss–Legendre integration gave $4.00 times 10^(-15)$ in this environment. We use $10^(-11)$ for cross-platform replay. At 5 K and +0.4 eV the adapter rejected an unresolved tail, leaving the rate unavailable. The optional backend is required to reproduce the integrated comparison. The independent quadrature is provided separately.

In an earlier heterogeneous control, shared and isolated energy grids gave rates agreeing within $3.34 times 10^(-16)$ relatively for reorganization energies of 0.02, 0.60 and 2 eV at 300 K. This checks implementation consistency under a specified spectrum. A change in contact scale and a change in conductance can yield the same directional rate.
The synthetic large-branch width is about 6,198 eV. It is an algebraic stress test outside a credible weak-coupling interpretation for these parameters. Its computed rates carry no physical assignment.
== Numerical limits
At the rounded conductance peak the optional solver merged two distinct roots. It also accepted the next higher represented value. Among 612 inputs deliberately concentrated near six detuning settings and three units, conversion changed two strict support decisions. The solver admitted 160 rounded SI signals above strict support. These cases test a roundoff allowance and cannot estimate how often it affects measurements.

#start("06   /   INTERPRETATION","Pose sensitivity and scope of inference")
== Paired synthetic example
We fit a synthetic silhouette using the generating identity plus 127 sampled rotations (seed 11) and a 0.10 nm translation grid. Threshold 0.5 and IoU tolerance 0.10 retained 54 rotation–translation pairs from eight rotations. Identity contributed 21 translations. A centered disk of radius 0.35 nm yielded 12 entry nodes. Radii 0.25 and 0.45 nm yielded nine and eleven respectively. All were connected to Cu601 at the 4 Å cutoff. The first and last poses illustrate what remains ambiguous.
#caption[*Table 2.* Two retained candidates for the same synthetic signal. The counts cover all shortest graph paths. Pose number follows the stored order.]
#table(columns:(1fr,1fr,1.2fr,1fr,1.4fr),[Pose],[IoU],[Entry],[Hops],[Shortest paths],
[1],[1.0000],[Lys408],[4],[2],
[54],[0.9003],[Val384],[5],[2])
Both shortest routes from Lys408 in this graph require Val432 and His398. One sequence is Lys408, Phe407, Val432, His398 and Cu601. A contact can connect residues far apart in the primary sequence. This example uses the geometric overlap order. Surface preferences supply a separate ranking.

A separate highest-entry study used the identity and 255 sampled rotations (seed 116), two Met468 conformers, three cutoffs from 3.9 to 4.1 Å and five lateral positions. In 132 of 256 poses the nearest copper set was unchanged across the 30 perturbation settings. No setting retained the same set across all poses. These are single-entry controls. Pooling them with the area-weighted distributions in Figure 2 would conflate different measurements.
The fixed-frame maps admit transit through other copper nodes. Barring transit did not change the minimum hop counts in these controls. A disconnected target is excluded from the minimum. The empty set represents no reachable target. The paired graph includes deposited edges, but no additional deposited-only edge occurred at this cutoff.
== Discussion
#discussion

#start("07   /   ADVERSARIAL CONTROLS","A high overlap can hide a different entry")
We generated three new synthetic silhouettes from rotations absent from the trial bank. Extrinsic x, y, z angles in degrees were (17, −33, 62), (48, 29, −110) and (129, 15, −8). The projected centroid and probe disk were fixed at (0.2, −0.3) nm. Pixel membership was computed by planar Delaunay triangulation, independently of the hull half-space search. Including the generating rotation alone gave IoU 1 at the assigned center in all cases.
#fig(4)[Case B. Left, generating outline in green and best sampled fit in dashed orange. The blue disk has radius 0.35 nm. Center and right, local amino-acid atoms shaded by relative height, darker toward the probe. The highlighted highest sites belong to Arg75 and Gln182. These are geometric projections.]
#caption[*Table 3.* Best overlap and angular separation from the generating rotation. Last column counts retained pairs giving the generating entry, divided by total pairs. Values in the same case share a target and nested trial banks.]
#table(columns:(1.1fr,1fr,1fr,1.5fr,1fr),[Case / trials],[IoU],[Angle],[True → fitted],[Matches],
[A / 128],[0.9195],[100.42°],[Pro263 → Tyr169],[0/2287],
[A / 512],[0.9640],[7.23°],[Pro263 → Pro423],[31/1754],
[B / 128],[0.9406],[175.43°],[Arg75 → Gln182],[3/378],
[B / 512],[0.9406],[175.43°],[Arg75 → Gln182],[5/1671],
[C / 128],[0.9274],[12.57°],[Gln22 → Pro23],[26/679],
[C / 512],[0.9274],[12.57°],[Gln22 → Pro23],[27/2948])
The best fit missed the generating entry in all six runs. This small designed challenge cannot estimate population error rates. The same convex-projection assumption is shared by both rasterizers.

== Controlling for scenario count
Nesting forces common mass to be nonincreasing. Repeating the center produced zero loss. Adding one neighboring position to the 13 central scenarios reduced mean common mass by 0.05883 to 0.06515 depending on direction. Adding all four reduced it by 0.16547 on average, with median loss 0.12539. Overlapping apertures prevent interpreting positions as independent replicates.

#start("08   /   REPRODUCIBILITY","Verification, availability and references")
== Software and data
The #link("https://github.com/sircastilho/qcore")[Q-CoRe repository] contains the public benchmark inputs, algorithms, Python figure scripts and regression tests. Use a full checkout for historical comparisons. The tested Python 3.14.11 environment included NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2 and Biopython 1.89. The tracked software baseline 86bd061 passed 645 standalone tests, with 31 skips and three historical expected failures. Enabling the optional kinetics backend yielded 674 passes and five expected failures, including the two strict inversion checks. These counts refer to overlapping runs. An intermittent interpreter crash during earlier testing has not been explained.

The structural study uses public coordinates and constructed controls. No raw STM measurement enters these figures. The optional kinetics backend is outside this distribution. The repository report describes known limitations and outstanding work. The authorship order follows the project record. This manuscript is a technical draft for review.
== References
#let ref(n,body,doi)=block[#set par(justify:false)
#text(size:10pt)[#strong(str(n)+".") #body #link("https://doi.org/"+doi)[#text(fill:teal)[doi:#doi]]]]
#ref(1,[Protein Data Bank. 6IQZ. High resolution structure of bilirubin oxidase from *Myrothecium verrucaria*, wild type.], "10.2210/pdb6IQZ/pdb")
#ref(2,[Cock PJA et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 25, 1422–1423 (2009).],"10.1093/bioinformatics/btp163")
#ref(3,[Shrake A, Rupley JA. Environment and exposure to solvent of protein atoms. Lysozyme and insulin. *J Mol Biol* 79, 351–371 (1973).],"10.1016/0022-2836(73)90011-9")
#ref(4,[Yen JY. Finding the K shortest loopless paths in a network. *Management Science* 17, 712–716 (1971).],"10.1287/mnsc.17.11.712")
#ref(5,[Landauer R. Spatial variation of currents and fields due to localized scatterers in metallic conduction. *IBM J Res Dev* 1, 223–231 (1957).],"10.1147/rd.13.0223")
#ref(6,[Marcus RA. On the theory of oxidation-reduction reactions involving electron transfer. I. *J Chem Phys* 24, 966–978 (1956).],"10.1063/1.1742723")
#ref(7,[Chidsey CED. Free energy and temperature dependence of electron transfer at the metal-electrolyte interface. *Science* 251, 919–922 (1991).],"10.1126/science.251.4996.919")
#ref(8,[Briechle BM et al. Current–voltage characteristics of single-molecule diarylethene junctions measured with adjustable gold electrodes in solution. *Beilstein J Nanotechnol* 3, 798–808 (2012).],"10.3762/bjnano.3.89")

#ref(9,[Beratan DN, Betts JN, Onuchic JN. Protein electron transfer rates set by the bridging secondary and tertiary structure. *Science* 252 (1991).],"10.1126/science.1656523")
#ref(10,[Tersoff J, Hamann DR. Theory of the scanning tunneling microscope. *Phys Rev B* 31, 805 (1985).],"10.1103/PhysRevB.31.805")
#ref(11,[Amyot R, Flechsig H. BioAFMviewer: An interactive interface for simulated AFM scanning of biomolecular structures and dynamics. *PLoS Comput Biol* 16 (2020).],"10.1371/journal.pcbi.1008444")
