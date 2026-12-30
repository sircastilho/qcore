#include "style11.typ"
#set document(title:"Q-CoRe | Paired structural workflow")
#tag[TASK 15   /   LOCAL INTEGRATION]
= From a calibrated map to candidate routes
#note[*Synthetic 6IQZ control.* Of 128 trial rotations, 54 poses survived the overlap criterion. All 54 had a connected entry to Cu601. They yielded twelve distinct start nodes. Counts depend on the sampled orientations.]
== Method and inputs
The new qcore_pair module calls the existing orientation and graph stages in sequence. Use the public 6IQZ PDB, protein and metals, default model and conformers, the TASK 11 synthetic footprint CSV and JSON calibration, and its illustrative surface scenario. Use a 0.5 signal threshold. The binary target and projected convex hull are compared by intersection area divided by union area on the calibrated raster. The search uses seed 11 and retains alternatives within 0.10 of best IoU. The optional surface model stores a separate preference ranking.

In each retained pose choose the highest standard amino-acid atom in a disk of radius 0.35 nm centered at (0,0). Count minimum graph hops to source row 9342, Cu601. Heavy-atom contacts within 4 Å can join nonbonded residues. Count tied minimum routes separately from five example paths. The first pose matches the synthetic silhouette exactly and starts at Lys408. Its two four-hop routes both pass through Val432 and His398. This is not proof of electronic transfer.

== Safeguards and verification
Preserve no entry, disconnected, already at target and connected outcomes. Check hashes and the selected structural universe between stages. A fresh output folder holds poses.json, graph.json and summary.json. Four independent tests checked the one-orientation control, source identity, obligatory nodes, existing output protection and invalid disk or target handling. All passed. No instrument calibration was inferred from display brightness.
== Replay
From the root set B to benchmarks/synthetic/task_11 and choose a new output directory. Use the project Python environment.
#raw("B=benchmarks/synthetic/task_11\npython -m qcore_pair benchmarks/structures/6IQZ/6IQZ.pdb \\\n  $B/footprint.csv $B/profile.json trial15 --threshold .5 \\\n  --disk 0 0 .35 --target-row 9342 --surface $B/surface.json --contacts\npython -m pytest -q tests/test_pair15.py",block:true)
