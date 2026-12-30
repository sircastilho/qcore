#include "style11.typ"
#set document(title:"Q-CoRe | Local review interface")
#tag[TASK 16   /   LOCAL REVIEW WINDOW]
= The same target can have different entries
#note[*Synthetic demonstration.* Two alternatives retained by one orientation search show different starting residues and different minimum hop counts. The pose selector preserves alternatives. No experimental image was fitted.]
#grid(columns:(1fr,1fr),image("figures/task_16/pose1.pdf",width:100%),image("figures/task_16/pose54.pdf",width:100%))
#cap[*Figure 1.* Synthetic 6IQZ silhouette. Cyan, projected convex hull. Red star, projected Cu601. White point, selected entry. Orange, disk of radius 0.35 nm. The disk is fixed in the map frame. Axes follow the calibrated pixel centers. Left, first pose. Right, last retained pose.]
#tab((1fr,1fr,1fr,1fr,1fr),hd[Pose],hd[IoU],hd[Entry],hd[Hops],hd[Min. routes],
[1],[1.0000],[Lys408],[4],[2],
[54],[0.9003],[Val384],[5],[2])
#cap[Table 1. The count includes all shortest routes. The window shows one example. A graph edge can be a nonbonded contact.]
== Operation and verification
Run #raw("python -m qcore_review") with a desktop and Tk. Select the synthetic example, specify a new output directory and run. The example uses the TASK 15 parameters. User inputs require a PDB or mmCIF, numeric CSV or NPZ, calibration JSON, target source row, threshold and disk. Surface preferences are optional. The original application remains available.

Run #raw("python -m benchmarks.window16") on a desktop to exercise a withdrawn window and export both frames. Tests in #raw("tests/test_review16.py") check the target, entry and first pixel corner against the identity projection. The test exercises the rendering path and selector, without testing every desktop configuration. A projected outline cannot resolve an experimental pose uniquely.
