# Can intrinsic residue descriptors predict single-enzyme STM contrast?

Research protocol for Q-CoRe · Daniel Castilho de Oliveira Neto (first author) and Filipe Camargo Dalmatti Alves Lima (advisor), KonoLab

## Evidence and starting hypothesis

[Task 19](../reports/TASK_19.md) found that 94.06% silhouette overlap could conceal a 175.43° rotation error. [Task 19B](../reports/TASK_19B.md) tracked 10,078 retained poses in synthetic 6IQZ tests. All ten rules missed the central reference residue in all six original searches. Nine recovered all six when given the generating rotation. Strong interface weighting displaced two exact fits. A 0.1 nm offset could change the entry, and a stable entry could still be wrong. A reference entry is the highest amino-acid atom in a 0.35 nm disk. It says nothing by itself about current. The new objective is to predict the intensity field, including its dim regions.

[Colombo et al. (2024), Fig. 2](https://doi.org/10.1021/acs.jpclett.4c01796) propose a lysine-rich face toward the support for BOD **2XLL** with EDC/NHS coupling on HOPG. Panel B reports 100 mV and 8.5 nA. Panel D gives apparent conductance profiles. Start with this face as a hypothesis. A schematic supplies no exact rotation matrix. Record landmarks and their uncertainty, compare 2XLL and 6IQZ only after structural mapping, and separate HOPG from graphene with or without pyrene tetrasulfonate. Test negative, neutral, positive and patterned surfaces separately. Surface-dependent pose preferences and field-induced electronic changes are distinct hypotheses.

[Oliveira et al. (2025), Figs. 1–10](https://doi.org/10.1007/s11030-024-10868-y) describe 20 amino acids, eight dipeptides, six tripeptides and four bioactive sequences. B3LYP/6-311G(d,p) with water PCM describes both Z and NZ forms. Trp dominates in the three Gly/Trp orders. Phe depends more on position. In Salamandrin-I terminal protonation shifts the dominant addition response from Trp to Phe while removal remains concentrated on Trp. These results motivate context controls. Free termini, metal coordination, disulfides and local electrostatics limit transfer to internal residues. Test isolated labels first, capped Gly-X-Gly models next and selected fragments last. No STM calibration follows from the paper.

## Proposed comparisons

1. Record the actual observable, bias convention, feedback, scan calibration, noise, mask, tip and preprocessing. Treat a display-only image as relative contrast. Compare line data along the reported lines only. Separate height, current, differential and apparent conductance. Never use an illustration as a calibrated array.
2. Retain geometry-only height, exposure and atom-count controls. Compare upper-surface sites, full columns and two-interface weighting. Preserve whole residues for chemical reporting. Project each selected atom once. Normalize within each residue for a per-residue contribution and model size separately. Overlap from expanded grid cells must not multiply signals.
3. Compare HOMO, LUMO, gap, hardness, donor and acceptor indices and atom-resolved Fukui responses where available. Test Z and NZ separately. HOMO and LUMO determine all four scalar derivatives under the paper's approximations. Avoid counting them as independent evidence. Higher acceptance means higher RA, stronger donation means lower RD. Set sign, units and reference before each comparison.
4. For lateral distance ρ and depth d in nm, a candidate projection is $K=\exp[-ρ^2/(2σ^2)-βd]$ with σ in nm and β in inverse nm. Vary resolution and attenuation independently. For a slab of thickness L, $e^{-βd}e^{-β(L-d)}=e^{-βL}$, so equal attenuation at both interfaces cannot encode depth. Compare asymmetric contacts against this control.
5. For nonempty regions compare sums, means, extrema, weighted sums and normalized weighted means. A smooth dominant-state candidate for values p and positive normalized weights w is

$$S_α=\frac{1}{α}\log\sum_i w_i e^{αp_i}.$$

Use the weighted mean at zero. Positive and negative infinite limits select the maximum and minimum. α has inverse descriptor units. Empty regions have undefined normalized scores. Compare energy windows $\sum_i w_i\exp[-(E_i-E_0)^2/(2σ_E^2)]$ with energies in eV, without assigning an electrode alignment. These are contrast hypotheses. No transmission, reorganization energy or kinetic rate is inferred.

## Optimization and ambiguity

Fix the contact face first. With a uniform support, isotropic probe and common center, axial rotation gives $I_θ(r,φ)=I_0(r,φ-θ)$. For $c_m(r)=(2π)^{-1}\int I(r,φ)e^{-imφ}dφ$, substitution gives $c'_m=e^{-imθ}c_m$. The radial mean and Fourier magnitudes are invariant. The image rotates. Magnitudes discard phase and can hide reflections. Use them for screening, then compare full maps, retaining angular ties. Check interpolation, centering and complete annuli. Clipping, irregular masks, anisotropy or patterned substrates can break this comparison.

Within training regions estimate model family M, parameters Θ, gain a and offset b by minimizing

$$L=\sum_{p\in T} w_p[Y_p-aS_p(M,Θ)-b]^2.$$

Fix intensity direction when known. Predefine parameter bounds, optimize azimuth and translation, then challenge the face with small tilts and alternative poses. Repeat all selection within each training fold. Reserve independent acquisitions or buffered spatial blocks wider than the correlation range. Evaluate held-out RMSE against geometry, Pearson and rank correlations, structural similarity, peak displacement, radial error and overlap of bright masks with training-defined thresholds. Repeat selection for randomized residue labels stratified by exposure, chemistry and depth. Account for the full model search. A single map supports internal prediction tests only.

For a region Ω report integrated contributions only under a nonnegative additive model. For candidate groups G compare held-out loss after refitting without G to the full fit. Include joint deletions, overlapping groups, spatially separated residues and matched controls. Report alternatives across poses, tip parameters and descriptor uncertainty. Abstain when alternatives cannot be distinguished. A deletion tests dependence of the prediction on a group. It does not demonstrate a physical mutation effect, a unique transport route or coherent interference.

## Status

This is a proposed optimization study. No experimental inversion, substrate-specific calibration or new production algorithm has been run. Preserve the negative results above as controls.
