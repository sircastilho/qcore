# Task 19B | Fixed comparison plan

Reuse Task 19 cases A–C at 128 and 512 rotations, seed 11, best IoU minus 0.10. Repeat with the generating rotation appended and the pool re-filtered. These diagnostics on known failures cannot constitute a blind validation. No model selection on outcomes.

Rank by IoU alone, then add uniform hydrophobic (1.5 H), negative or positive substrate (+3 Q or −3 Q), both terms together for each sign, replace H by the Task 11 Gaussian patch for negative substrate, replace Q by alternative His labels for negative uniform combination, and scale both uniform negative terms by 1/3 and 3. Preserve input order on exact ties. No Cu or entry information enters the score.

Report angular and lateral error, central entry recovery and first matching rank. Perturb the fixed tip by one pixel in each axial direction. Count overlying centers at each copper separately. Require correct central entry and agreement across the five probe positions for a stable correct call. Abstain from unique assignment if retained central entries disagree. This is a conservative synthetic control, without a calibrated confidence threshold.
