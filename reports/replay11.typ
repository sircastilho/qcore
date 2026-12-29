= Reproduction and scope
Use the Q-CoRe working tree based on 460cfc0 plus the orientation, channels and workflow modules. The terminal launchers and legacy occupancy model remain unchanged. Tests used Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1, Biopython 1.89 and Matplotlib. Public input: RCSB PDB 6IQZ v2.2, bilirubin oxidase, first model, automatic residue conformers. No private input is needed for the demonstration.
#text(size:9pt)[#raw("SHA-256 bcb739d4124313fc95b68163e91b044ef8089352d53f95ed5d4a1a90edd8790a")]
== Commands from the project root
#block(fill:rgb("#eef3f5"),inset:9pt,width:100%)[
#set text(size:9pt)
```sh
python -m benchmarks.validation11
python -m benchmarks.blind11
python -m benchmarks.public12
python -m pytest -q
p=benchmarks/structures/6IQZ/6IQZ.pdb
d=benchmarks/synthetic/task_11
python qcore_workflow.py orient "$p" poses.json --scope protein-metals \
  --image "$d/footprint.csv" --profile "$d/profile.json" --threshold 0.5 \
  --surface "$d/surface.json" --samples 128 --seed 11 --tolerance 0.10
python qcore_workflow.py channels "$p" graph.json --scope protein-metals \
  --alignment poses.json --disk 0 0 0.35 --target-row 9342 -k 5
```
]
The example uses a simulated xy silhouette at 0.10 nm pitch and an identity rotation in the bank. The target is source row 9342 of this exact file, not a universal serial. Use new output paths. A graph-only run without endpoint flags lists the available sites. Preserve calibration, masks, source files, pose JSON and graph JSON. The source row, internal model and selection must match between stages.
== Review record
The standalone suite returned 469 passes and 17 optional skips. The local integrated suite returned 486 passes. Both had three expected failures in historical Alpha covering internal faces, maxima and insertion codes. The initial CLI test exposed file reading before unsupported-format rejection. Validation now precedes the read. The two scripts for public controls and the independent orientation oracle are separate from production. A separate reviewer checked refinement and path counting. None of these checks validates an experimental registration.

Use the refinement flag for a separate sensitivity run. For any experimental analysis first obtain calibrated native channels, a directed scan frame, acquisition provenance and independent validation of the pose. Keep counterfactual substrate preferences separate from established chemistry.
