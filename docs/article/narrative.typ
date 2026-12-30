#let introduction = [
A spatially resolved measurement and a molecular structure describe different aspects of a sample. A scanning tunnelling microscopy (STM) map associates a signal with lateral coordinates under specific acquisition conditions. An atomic model describes a three-dimensional arrangement of chemical sites. Even if their outlines agree, several molecular orientations can place different residues under the same probe position. A second ambiguity arises inside the protein, where several residue sequences may connect one surface site to a buried metal.

Q-CoRe addresses these ambiguities by retaining the intermediate assignments. Which atoms lie inside a region? Which complete residues do those atoms represent? Which entries and metal targets remain plausible as the probe geometry changes? A user can examine each step before introducing a transport model. This separation also makes a negative result informative. A change in the selected entry can explain a change in the reported route even when every interatomic distance remains fixed.

We use the deposited structure of *Myrothecium verrucaria* bilirubin oxidase (PDB 6IQZ, chain A) \[1\] as a structural benchmark. Its four copper sites allow a direct test of how often a geometric rule selects several targets equally well. Synthetic footprints provide a known generating transformation for testing registration. The resulting comparisons concern structural identifiability under explicit assumptions. They cannot establish an experimental adsorption geometry or assign electron flux to a particular route.
]

#let structural = [
== Structural identity
Q-CoRe reads PDB and mmCIF records with support from Biopython \[2\]. Residue identity preserves the source, model, available author and label identifiers, chain, component, hetero status, sequence and insertion code. Atom identities additionally distinguish atom sites and alternate locations. This matters when chains share sequence numbers or deposited serial numbers recur across models.

Each analysis selects one model. At a residue site the default rule ranks candidate component and alternate combinations by mean reported occupancy of their specific atoms. A missing occupancy score ranks below an observed nonnegative score. Shared atoms supplement each candidate without duplicating its specific sites. Ties favor more selected atoms and then follow a deterministic identifier and row order. The resulting selection is one reproducible structural hypothesis. Alternate choices can be compared separately.

== Geometric cells and complete residues
For one coordinate with finite bounds $a < b$ and $N$ positive integer slots, define edges $x_i=a+i(b-a)/N$. Internal cells include the lower face and exclude the upper face. The last cell includes $b$. For $x in [a,b]$ the corresponding index is
$ i(x)=min(N-1, floor(N(x-a)/(b-a))). $
The implementation checks the domain before assigning an index. It forms rational edges from the supplied values and, for binary64 lookup, rounds each internal threshold upward to the first representable value at or above that edge. A rightward binary search counts the thresholds reached. This preserves exact face ownership for the represented inputs without introducing a physical tolerance.

Cartesian products give $N_x N_y N_z$ cells, including empty ones. When $a=b$, all positions on that axis use the final slot. The remaining slots preserve the requested indexing. Cell volume is then zero and volume-normalized descriptors are undefined.

Let $A$ be the selected atoms, $A_C$ the atoms assigned geometrically to cell $C$, and $A_r$ the selected atoms of residue $r$. The validation tests check geometric conservation by identity. Expansion then follows the intersection rule
$ sum_C bold(1)(u in A_C) = 1 quad (u in A), quad
  E_C = union_(r: A_r inter A_C != emptyset) A_r. $
A residue spanning two cells contributes all its selected atoms to both expanded sets. Thus $A_C subset.eq E_C$ and $union_C E_C = A$. Completeness refers to the selected structural records and cannot restore atoms absent from the deposit.

For nonempty $A$, the expansion factor $F = sum_C abs(E_C)/abs(A)$ measures mean multiplicity. The extent of $E_C$ can exceed the cell bounds. Dividing its count by cell volume gives a composition descriptor sensitive to that overlap. A physical occupied fraction would instead require integrating the union of atomic volumes inside the cell. The legacy sampled estimator remains unsuitable for quantitative occupancy claims.

]
#let projection = [
== Calibrated projection and surface preference
A map profile specifies the observable, units, processing history and directed pixel geometry. Row $i$ and column $j$ have center $bold(x)_(i j)=bold(o)+i bold(v)_r+j bold(v)_c$, where $bold(o)$ is the first pixel center and the two vectors are calibrated steps. A synthetic binary silhouette can test coordinate handling independently of tunnelling contrast.

For each trial rotation, the paired workflow projects the selected coordinates onto the lateral plane and rasterizes their convex hull. It scores translated footprints $P$ against a thresholded mask $M$ by intersection over union,
$ J(P,M)=abs(P inter M)/abs(P union M). $
Positive-overlap candidates within the specified tolerance of the best score are retained. A convex hull loses depth and bridges concavities. Rotations that agree in silhouette may therefore disagree on the uppermost residue. The search records potential truncation at image boundaries.

Optional surface scoring evaluates the opposite face of the molecule. The workflow estimates exposed areas $A_i$ with a Shrake–Rupley-type surface sampling procedure \[3\], using 128 directions per atom and a 0.14 nm solvent probe. For height $z_i$ above the supporting plane and positive length $ell$, define the contribution $c_i = A_i exp(-z_i/ell)/(sum_j A_j)$. The score is
$ S = w_0 J + w_h H sum_i c_i h_i P_i - w_q Q sum_i c_i q_i. $
Here $h_i$ and $q_i$ are binary hydrophobic and signed site labels, $H$ and $Q$ specify substrate hydrophobicity and signed charge preference, and $P_i$ is one or a Gaussian lateral patch factor. The nonnegative weights control the three terms. Negative $Q$ favors positive labels near the interface. These dimensionless preferences allow controlled comparisons with the geometry-only order. They supply neither partial charges nor adsorption energies.

== Metal records and structural routes
Element records identify supported metals. Deposited connections retain their provenance, including unresolved assignments. Element-pair distance screens provide separate coordination candidates. A metal and a donor can satisfy both descriptions. A short separation alone establishes neither the metal oxidation state nor its participation in a redox step.

Within a specified lateral disk, the paired analysis selects the highest standard amino-acid atom in each candidate pose. Its residue becomes the starting node. The graph groups nonmetal sites by residue and gives each metal atom its own node. A geometric edge requires at least one inter-node heavy-atom pair at a positive distance within the cutoff. Nonbonded neighbors can therefore participate. The general graph also retains resolved deposited edges beyond the geometric cutoff. Contact-only controls must specify which edge classes they admit.

Each edge costs one hop. For distinct connected endpoints $s,t$, breadth-first traversals give minimum hop counts $d$ and shortest-path multiplicities $n$. An internal node $v$ lies on a shortest route exactly when
$ d(s,v)+d(v,t)=d(s,t). $
In that case $n(s,v)n(v,t)$ shortest routes pass through it. Each such route decomposes uniquely into two shortest segments. If their count equals $n(s,t)$, all shortest routes require that node. This statement allows longer alternatives. A separate loopless path enumeration following Yen \[4\] supplies examples whose recurrence depends on the requested number and tie order.

The output distinguishes an absent entry, a coincident target, a disconnected pair and a connected pair. When several metals share the minimum hop count, retaining the full target set avoids breaking symmetry by file order.
]

#let discussion = [
A useful distinction in the benchmark is the difference between robustness of a target assignment and robustness of a route. Several entries can lead to the same nearest copper set through different intermediates. Conversely, a small lateral displacement can switch the entry across a boundary between distinct target sets. Agreement after aggregation can therefore conceal substantial changes in residue contributions.

The structural controls and the transport calculations constrain different questions. A contact graph identifies candidate sequences of spatial neighbors. Its hop metric assigns the same cost to chemically different contacts. Computing an electronic coupling would require additional information about the participating states and their interactions. Likewise, the number of retained poses depends on the sampled rotations, translations and overlap tolerance. It cannot be read as an equilibrium population.

An experimental test should preserve the original calibrated channel, processing mask and applied transformations. Independent landmarks could then evaluate whether the projected alternatives locate features outside the region used for alignment. Repeating the analysis under plausible segmentation, conformer and probe choices would reveal which assignments survive each perturbation. Native voltage sweeps and independent constraints on contact parameters would be needed to assess kinetic predictions. Until such evidence is available, reporting the competing assignments makes the limits of structural inference explicit.
]
